"""Download approved open files to an immutable versioned cache. No extraction or execution."""

import concurrent.futures as cf
import hashlib
import json
import sys
import time
import zipfile
from datetime import UTC, datetime
from pathlib import Path
from urllib.parse import parse_qs, unquote, urlsplit
from xml.etree import ElementTree as ET

import requests
from screen import OUT, lookup

ROOT = Path(__file__).resolve().parent
HREF = "{http://www.w3.org/1999/xlink}href"
LIMIT = 210 * 1024 * 1024


def chosen(run):
    metadata = {r["pmcid"]: r for r in lookup(OUT / "cache" / run)}
    result = {}
    for line in (ROOT / f"selection_{run}.txt").read_text().splitlines():
        topic, *numbers = line.split()
        for number in numbers:
            pmc = "PMC" + number
            if pmc in result or pmc not in metadata:
                raise ValueError(pmc)
            result[pmc] = dict(metadata[pmc], topic=topic)
    return result


def valid(path, url, pmc):
    data = path.read_bytes()
    expected = parse_qs(urlsplit(url).query).get("md5")
    if not data or (expected and hashlib.md5(data).hexdigest() != expected[0]):
        raise ValueError("md5 or length")
    ext = Path(urlsplit(url).path).suffix.lower()
    if ext == ".xml":
        root = ET.fromstring(data)
        if root.tag != "article" or not any(
            (n.text or "").replace("PMC", "") == pmc[3:]
            for n in root.findall("./front/article-meta/article-id")
        ):
            raise ValueError("article identity")
    elif ext == ".pdf":
        if b"%PDF-" not in data[:1024] or b"%%EOF" not in data[-4096:]:
            raise ValueError("pdf signature")
    elif ext in [".zip", ".xlsx", ".docx", ".pptx"]:
        with zipfile.ZipFile(path) as z:
            if (
                not z.namelist()
                or sum(x.file_size for x in z.infolist()) > 600 * 1024 * 1024
                or z.testzip()
            ):
                raise ValueError("zip integrity")
    elif ext in (".xls", ".doc", ".ppt"):
        if not data.startswith(b"\xd0\xcf\x11\xe0"):
            raise ValueError("OLE signature")
    elif b"<html" in data[:1000].lower():
        raise ValueError("html interstitial")
    return dict(sha256=hashlib.sha256(data).hexdigest(), size=len(data))


def fetch(pm, url, kind, sealed, run):
    parsed = urlsplit(url)
    filename = unquote(parsed.path.rsplit("/", 1)[-1])
    if (
        parsed.scheme != "https"
        or parsed.netloc != "pmc-oa-opendata.s3.amazonaws.com"
        or filename != Path(filename).name
        or filename in (".", "..", "")
    ):
        raise ValueError("unexpected URL")
    target = OUT / "documents" / run / ("reserved" if sealed else "open") / pm / filename
    rec = dict(
        pmcid=pm, kind=kind, filename=filename, url=url, status="failed", local_file="", error=""
    )
    target.parent.mkdir(exist_ok=True, parents=True)
    temp = target.with_name(filename + ".part")
    for attempt in range(4):
        try:
            if not target.exists():
                with requests.get(url, timeout=(12, 40), stream=True, allow_redirects=False) as res:
                    if res.status_code != 200:
                        raise ValueError("HTTP " + str(res.status_code))
                    with temp.open("wb") as fp:
                        for b in res.iter_content(65536):
                            fp.write(b)
                            if fp.tell() > LIMIT:
                                raise ValueError("size limit")
                valid(temp, url, pm)
                temp.replace(target)
            rec.update(
                **valid(target, url, pm),
                status="verified",
                error="",
                local_file=str(target),
                retrieved_utc=datetime.fromtimestamp(target.stat().st_mtime, UTC).isoformat(),
            )
            return rec
        except Exception as err:
            temp.unlink(missing_ok=True)
            rec["error"] = type(err).__name__ + ": " + str(err)[:120]
            if target.exists() or "limit" in str(err):
                break
            time.sleep(1.5**attempt)
    return rec


def load_one(r, run):
    pm = r["pmcid"]
    sealed = r["topic"] == "reserve"
    main = fetch(pm, r["xml_url"], "article", sealed, run)
    files = [main]
    if main["status"] == "verified":
        root = ET.parse(main["local_file"])
        # Only source-file links, never inline figures. Reserved records expose no text.
        urls = {unquote(urlsplit(u).path.rsplit("/", 1)[-1]): u for u in r["media_urls"]}
        names = set()
        for node in root.iter():
            if node.tag in ("supplementary-material", "inline-supplementary-material", "media"):
                for item in node.iter():
                    name = item.get(HREF, "")
                    if (
                        name
                        and not name.startswith(("http", "ftp", "#"))
                        and item.tag not in ("graphic", "inline-graphic", "ext-link")
                    ):
                        names.add(unquote(name.split("/")[-1]))
        for name in sorted(names):
            if name in urls:
                files.append(fetch(pm, urls[name], "supplement", sealed, run))
            else:
                files.append(
                    dict(
                        pmcid=pm,
                        kind="supplement",
                        filename=name,
                        url="",
                        local_file="",
                        status="unlisted",
                        error="not in PMC media inventory",
                    )
                )
    cache = OUT / "cache" / run / "checks"
    cache.mkdir(exist_ok=True, parents=True)
    (cache / (pm + ".json")).write_text(json.dumps(files, indent=2))
    print(pm, len(files), sum(f["status"] != "verified" for f in files), flush=True)
    return files


if __name__ == "__main__":
    run = sys.argv[1]
    with cf.ThreadPoolExecutor(7) as pool:
        list(pool.map(lambda r: load_one(r, run), chosen(run).values()))
