"""Download the openly reachable full texts and supplements listed in catalog.csv.

Each catalog row may list artifacts as space-separated ``kind:url`` pairs. Rows with no
artifact are subscription papers and are recorded as ``link_only`` with their DOI.
Files land in ``outputs/alkaliprotein/mechanism-library/<paper_id>/`` and a manifest
records the URL, HTTP outcome, byte count and SHA-256 of every attempt.
"""

import argparse
import csv
import json
import time
from datetime import UTC, datetime
from hashlib import sha256
from pathlib import Path
from urllib.error import HTTPError, URLError
from urllib.request import Request, urlopen

HERE = Path(__file__).resolve().parent
CATALOG = HERE / "catalog.csv"
DEFAULT_OUTPUT = HERE.parents[2] / "outputs/alkaliprotein/mechanism-library"
USER_AGENT = "Mozilla/5.0 (Macintosh) AlkaliProtein-mechanism-library/0.1"
EXTENSIONS = {"jats": ".xml", "supp": ".zip", "pdf": ".pdf", "html": ".html"}
# Europe PMC and NCBI answer transient 429/5xx under load.
RETRY_STATUS = {429, 500, 502, 503, 504}


def load_catalog(path=CATALOG):
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle))


def artifacts(row):
    """Return (kind, url) pairs from the catalog fetch column."""
    pairs = []
    for token in row["fetch"].split():
        kind, _, url = token.partition(":")
        if kind not in EXTENSIONS or not url.startswith("https://"):
            raise ValueError(f"{row['paper_id']}: unreadable fetch token {token}")
        pairs.append((kind, url))
    return pairs


def looks_valid(kind, body):
    """Reject error and bot-check pages served with status 200."""
    head = body[:512].lstrip().lower()
    if kind == "pdf":
        return body.startswith(b"%PDF")
    if kind == "supp":
        return body.startswith(b"PK")
    if kind == "jats":
        return head.startswith(b"<?xml") and b"<body" in body
    return b'name="citation_title"' in body


def download(url, attempts, timeout):
    error = None
    for attempt in range(attempts):
        request = Request(url, headers={"User-Agent": USER_AGENT})
        try:
            with urlopen(request, timeout=timeout) as response:
                return response.status, response.headers.get("Content-Type", ""), response.read()
        except HTTPError as exc:
            error = exc
            if exc.code not in RETRY_STATUS:
                return exc.code, exc.headers.get("Content-Type", ""), b""
        except (URLError, TimeoutError) as exc:
            error = exc
        time.sleep(5 * (attempt + 1))
    return None, str(error), b""


def fetch(rows, output, attempts, timeout, refresh):
    manifest_path = output / "manifest.json"
    manifest = {}
    if manifest_path.is_file():
        manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    for row in rows:
        paper = row["paper_id"]
        pairs = artifacts(row)
        entry = {"doi": row["doi"], "access": row["access"], "license": row["license"], "files": {}}
        previous = manifest.get(paper, {}).get("files", {})
        if not pairs:
            entry["status"] = "link_only"
            manifest[paper] = entry
            continue
        for kind, url in pairs:
            target = output / paper / f"{kind}{EXTENSIONS[kind]}"
            if target.is_file() and not refresh and previous.get(kind, {}).get("status") == "ok":
                entry["files"][kind] = previous[kind]
                continue
            status, content_type, body = download(url, attempts, timeout)
            record = {
                "url": url,
                "http_status": status,
                "content_type": content_type,
                "fetched_at": datetime.now(UTC).isoformat(timespec="seconds"),
            }
            if status == 200 and looks_valid(kind, body):
                target.parent.mkdir(parents=True, exist_ok=True)
                target.write_bytes(body)
                record.update(
                    status="ok",
                    path=str(target.relative_to(output)),
                    bytes=len(body),
                    sha256=sha256(body).hexdigest(),
                )
            else:
                record["status"] = "failed"
            entry["files"][kind] = record
            print(f"{paper:16s} {kind:5s} {record['status']:6s} {status}")
        states = {record["status"] for record in entry["files"].values()}
        entry["status"] = "ok" if states == {"ok"} else "partial" if "ok" in states else "failed"
        manifest[paper] = entry
        output.mkdir(parents=True, exist_ok=True)
        manifest_path.write_text(
            json.dumps(manifest, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
        )
    output.mkdir(parents=True, exist_ok=True)
    manifest_path.write_text(
        json.dumps(manifest, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
    )
    return manifest


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT)
    parser.add_argument("--only", nargs="*", help="paper_id values to fetch")
    parser.add_argument("--attempts", type=int, default=4)
    parser.add_argument("--timeout", type=float, default=120)
    parser.add_argument(
        "--refresh", action="store_true", help="re-download files already marked ok"
    )
    args = parser.parse_args()
    rows = load_catalog()
    if args.only:
        unknown = set(args.only) - {row["paper_id"] for row in rows}
        if unknown:
            parser.error(f"unknown paper_id: {', '.join(sorted(unknown))}")
        rows = [row for row in rows if row["paper_id"] in args.only]
    manifest = fetch(rows, args.output, args.attempts, args.timeout, args.refresh)
    counts = {}
    for entry in manifest.values():
        counts[entry["status"]] = counts.get(entry["status"], 0) + 1
    print(json.dumps(counts, ensure_ascii=False))


if __name__ == "__main__":
    main()
