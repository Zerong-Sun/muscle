"""Verify selected figure files against the previously archived metadata."""

import csv
import hashlib
import json
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from urllib.parse import parse_qs, urlparse

ROOT = Path(__file__).resolve().parent
MEDIA = Path("outputs/properties/v10/figures")
SELECTION = {"4720410": [1], "10165151": [2], "13042536": [1, 3], "6995580": [0], "5855647": [1, 2]}


def fetch(k):
    p, i = k
    pm = "PMC" + p
    rec = json.loads(
        Path(f"outputs/properties/v10/cache/20261219v10/metadata/{pm}.json").read_text()
    )["records"][0]
    assert rec["is_pmc_openaccess"] and not rec["is_retracted"]
    u = rec["media_urls"][i]
    url = urlparse(u)
    assert url.hostname == "pmc-oa-opendata.s3.amazonaws.com" and url.path.endswith(
        (".jpg", ".webp")
    )
    path = MEDIA / pm / Path(url.path).name
    if not path.exists() and "--fetch" in sys.argv:
        path.parent.mkdir(exist_ok=True, parents=True)
        raw = subprocess.check_output(["curl", "-fsS", "--retry", "2", "--max-time", "30", u])
    else:
        raw = path.read_bytes()
    assert hashlib.md5(raw).hexdigest() == parse_qs(url.query)["md5"][0] and (
        raw.startswith(b"\xff\xd8") if url.path.endswith(".jpg") else raw[8:12] == b"WEBP"
    )
    if not path.exists():
        path.write_bytes(raw)
    return dict(
        pmcid=pm,
        filename=path.name,
        license=rec["license_code"],
        local_file=str(path),
        url=u,
        sha256=hashlib.sha256(raw).hexdigest(),
        size=len(raw),
    )


if __name__ == "__main__":
    with ThreadPoolExecutor(max_workers=3) as pool:
        rows = list(pool.map(fetch, [(p, i) for p, indices in SELECTION.items() for i in indices]))
    with (ROOT / "figures.csv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    print(len(rows))
