"""Recheck omitted material, validating article bodies before counting hits."""

import csv, json, time, sys, re, subprocess, hashlib, html
from datetime import datetime
from pathlib import Path
from urllib.parse import urlencode
from concurrent.futures import ThreadPoolExecutor

HERE = Path(__file__).resolve().parent
old = HERE.parent / "v6/results/2026-12-31"
terms = ["1kwgA03", "1kwg", "O69315", "mdCATH"]


def records(p):
    with p.open() as f:
        return list(csv.DictReader(f))


def fetch(url):
    row = dict(
        time=datetime.now().astimezone().isoformat(timespec="seconds"),
        url=url,
        status="",
        sha="",
        n="",
        title="",
        domain="",
        structure="",
        protein="",
        mdcath="",
    )
    a = subprocess.run(
        ["curl", "-sSL", "--max-time", "38", "-w", "%{http_code}", url], capture_output=True
    )
    data = a.stdout[:-3]
    row.update(
        status="curl" + str(a.returncode) if a.returncode else a.stdout[-3:].decode(),
        sha=hashlib.sha256(data).hexdigest(),
    )
    return row, data


def articles():
    for item in records(old / "bioc.csv"):
        if item["status"] == "200":
            continue
        k = item["pmc"]
        for url in [
            "https://pmc.ncbi.nlm.nih.gov/articles/" + k + "/",
            "https://www.ebi.ac.uk/europepmc/webservices/rest/" + k + "/fullTextXML",
        ]:
            r, d = fetch(url)
            if r["status"] == "200":
                s = d.decode(errors="replace")
                m = re.search("<(?:article-title|title)>(.+?)</(?:article-title|title)>", s, re.S)
                if m:
                    r["title"] = html.unescape(re.sub("<.*?>", "", m[1])).strip()[:160]
                body = (
                    re.search(r"<article\b[^>]*>(.*)</article>", s, re.S)
                    if not url.endswith("XML")
                    else re.search(r"<body>(.*)</body>", s, re.S)
                )
                if body and len(body[1]) > 4000 and k in s:
                    txt = " ".join(html.unescape(re.sub("<[^>]+>", " ", body[1])).lower().split())
                    r["n"] = len(txt)
                    for name, t in zip(["domain", "structure", "protein", "mdcath"], terms):
                        r[name] = txt.count(t.lower())
            yield r
            time.sleep(2)
            if r["n"]:
                break


def indexes():
    for root, attr in [
        ("https://dataverse.harvard.edu/api/search?", "q"),
        ("https://api.datacite.org/dois?", "query"),
    ]:
        for term in terms:
            params = {attr: term}
            if attr == "q":
                params.update(type="dataset", per_page=25)
            else:
                params.update({"client-id": "gdcc.harvard-dv", "page[size]": 25})
            r, d = fetch(root + urlencode(params))
            if r["status"] == "200":
                try:
                    data = json.loads(d)
                    r["n"] = data["data"]["total_count"] if attr == "q" else data["meta"]["total"]
                except (ValueError, KeyError, TypeError):
                    r["status"] = "unparsed"
            yield r
            time.sleep(6)


def save(target, rows):
    with target.open("x") as f:
        for i, r in enumerate(rows):
            if i == 0:
                w = csv.DictWriter(f, fieldnames=list(r), lineterminator="\n")
                w.writeheader()
            w.writerow(r)
            f.flush()


if __name__ == "__main__":
    out = Path(sys.argv[1])
    with ThreadPoolExecutor(2) as pool:
        list(pool.map(lambda x: save(out / (x.__name__ + ".csv"), x()), [articles, indexes]))
