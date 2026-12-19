"""Release-specific intake reusing locked PMC file checks and unique-source matching."""

import csv
import json
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import acquire
from discover import CACHE, HOME
from screen import lookup

SOURCE = Path(__file__).resolve().parent
EXCLUDE = {
    "PMC" + p
    for p in "2311311 12759163 13566255 13316540 11320737 11769000 7187199 4425016".split()
}


def selected():
    hits = json.loads((CACHE / "hits.json").read_text())
    for r in lookup(CACHE):
        if r["pmcid"] in EXCLUDE or r["media_urls_truncated"]:
            continue
        h = hits.get(str(r["pmid"]))
        if h:
            assert h["doi"].lower() == r["doi"].lower() and r["pmcid"] == h["pmcid"]
        topic = "storage" if h and set(h["topics"]) & {"storage", "activity"} else "paired"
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
    # A separate source graph, intentionally not counted as a supplementary file.
    pm = "PMC4839689"
    (row,) = [r for r in rows if r["pmcid"] == pm]
    (url,) = [u for u in row["media_urls"] if "g001.jpg" in u]
    result = acquire.fetch(pm, url, "figure", False, CACHE.name)
    assert result["status"] == "verified"
