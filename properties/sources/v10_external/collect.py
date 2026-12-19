"""Release-specific intake reusing locked PMC file checks and unique-source matching."""

import csv
import json
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import acquire
from discover import CACHE, HOME
from screen import lookup

SOURCE = Path(__file__).resolve().parent
EXCLUDE = set()


def selected():
    hits = json.loads((CACHE / "hits.json").read_text())
    with (SOURCE.parent / "v8_external/papers.csv").open() as fp:
        old = {r["pmcid"] for r in csv.DictReader(fp)}
    with (SOURCE.parent / "v9_external/papers.csv").open() as fp:
        old.update(r["pmcid"] for r in csv.DictReader(fp))
    for r in lookup(CACHE):
        if r["pmcid"] in old:
            continue
        if r["pmcid"] in EXCLUDE or r["media_urls_truncated"]:
            continue
        h = hits.get(str(r["pmid"]))
        if h:
            assert h["doi"].lower() == r["doi"].lower() and r["pmcid"] == h["pmcid"], r["pmcid"]
        topic = "heat_repeat"
        yield dict(r, topic=topic)


def save(file, data):
    with (SOURCE / file).open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(data[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(data)


if __name__ == "__main__":
    acquire.OUT = HOME
    rows = list(selected())
    print("Eligible", len(rows), flush=True)
    with ThreadPoolExecutor(5) as pool:
        files = [
            i for group in pool.map(lambda r: acquire.load_one(r, CACHE.name), rows) for i in group
        ]
    print(
        "Failed",
        [(i["pmcid"], i["filename"], i["error"]) for i in files if i["status"] != "verified"],
    )
