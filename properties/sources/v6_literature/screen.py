"""Compare metadata using publication identifiers only. No legacy outcome columns."""

import csv
import json
import re
import sys
from pathlib import Path

import duckdb

OUT = Path("outputs/properties/v6")
BASE = Path("outputs/properties/v5/local/properties.duckdb")


def identifiers():
    old = set()
    with duckdb.connect(str(BASE), read_only=True) as db:
        for t, c in db.execute("""select table_name,column_name from information_schema.columns
            where column_name in
            ('doi','pmid','study_id','source_url','source_urls_json')""").fetchall():
            for (v,) in db.execute(
                f'SELECT DISTINCT "{c}" FROM "{t}" WHERE "{c}" IS NOT NULL'
            ).fetchall():
                s = str(v).lower().strip()
                old.add(s)
                old.update(
                    re.findall(r'pmc\d+|10\.\d{4,9}/[^"\s?#]+|(?<=pubmed.ncbi.nlm.nih.gov/)\d+', s)
                )
    return old


def key(s):
    return re.sub(r"[^\w]+", "", s.casefold())


def lookup(folder):
    old = identifiers()
    if folder.name > "20261218":
        home = Path(__file__).parent
        previous = [
            home / "papers.csv",
            *(p for p in home.glob("????????/papers.csv") if p.parent.name < folder.name),
        ]
        for src in previous:
            with src.open() as fp:
                for entry in csv.DictReader(fp):
                    old.update(
                        [entry["pmid"], entry["pmcid"].lower(), entry["doi"], key(entry["title"])]
                    )
        old.update(["pmc3318136", "pmc6370780", "pmc6957671"])
    seen = set()
    for f in sorted((folder / "metadata").glob("*.json")):
        for r in sorted(json.loads(f.read_text())["records"], key=lambda r: -int(r["version"])):
            if (
                not r["is_pmc_openaccess"]
                or r["is_retracted"] is not False
                or not r["xml_url"]
                or not r["pmid"]
                or not r["doi"]
            ):
                continue
            keys = {str(r["pmid"]), r["pmcid"].lower(), r["doi"].lower(), key(r["title"])}
            if keys & (old | seen):
                continue
            seen.update(keys)
            yield r


def topic(r):
    return (
        "reserve" if "reserve" in r["topics"] else "md" if "md" in r["topics"] else r["topics"][0]
    )


if __name__ == "__main__":
    folder = OUT / "cache" / sys.argv[1]
    data = json.loads((folder / "hits.json").read_text())
    for r in lookup(folder):
        h = data.get(str(r["pmid"]))
        if not h or r["doi"].lower() != h["doi"]:
            continue
        has = any(
            re.search(r"\.(pdf|docx?|zip|xlsx?|pptx?|csv|txt|tif)(\?|$)", u, re.I)
            for u in r["media_urls"]
        )
        print(topic(h), r["pmcid"][3:], int(has), r["title"][:115])
