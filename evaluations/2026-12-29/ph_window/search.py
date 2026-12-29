"""Europe PMC title/abstract discovery. Results are bibliographic records."""

import csv
import json
import sys
import time
from pathlib import Path
from urllib.parse import urlencode
from urllib.request import urlopen

API = "https://www.ebi.ac.uk/europepmc/webservices/rest/search"
CUT = "2026-12-29"
IG = "antibody|antibodies|IgG|immunoglobulin"
GLOB = "albumin|globulin|hemoglobin|haemoglobin|myoglobin|lactoglobulin|casein"
TOPICS = {
    "acid_antibody": [
        IG,
        "low pH|acidic pH|acid stress|acid-induced",
        "aggregation|aggregates|unfolding|refolding|neutralization|neutralisation|fragmentation",
    ],
    "base_antibody": [
        IG,
        "high pH|alkaline pH|alkaline stress|basic pH",
        "aggregation|deamidation|unfolding|fragmentation|stability",
    ],
    "return": [
        GLOB + "|IgG",
        "pH jump|acid denaturation|alkaline denaturation|low pH|high pH|pH shift",
        "refolding|renaturation|neutralization|neutralisation|reversibility|reversible",
    ],
    "food": [
        "pH shifting|pH shift|pH-shifted",
        "protein|proteins|globulin|albumin",
        "structure|structural|refolding|solubility|aggregation",
    ],
    "base_structure": [
        "alkaline denaturation|alkali denaturation|alkali-induced|alkaline unfolding|high pH",
        GLOB + "|peptide|insulin",
        "unfolding|refolding|denaturation|aggregation|conformation|degradation",
    ],
    "proteomics": [
        "proteome-wide|proteomics|high throughput|high-throughput|massively parallel",
        "acid stress|pH-dependent|alkaline stress|pH-induced|low pH|high pH",
        "protein stability|protein solubility|protein aggregation|folding stability|acid stability",
    ],
    "affinity": [
        "affinity ligand|protein A|affinity chromatography",
        "alkali stability|alkaline stability|alkali resistance|alkaline resistance|"
        "alkali tolerance",
        "stability|cleaning|degradation|ligand",
    ],
}


def fetch(q):
    cursor = "*"
    rows = []
    while True:
        args = dict(query=q, pageSize=500, format="json", cursorMark=cursor)
        for i in range(4):
            try:
                with urlopen(API + "?" + urlencode(args), timeout=42) as stream:
                    data = json.load(stream)
                break
            except OSError:
                if i == 3:
                    raise
                time.sleep(2**i)
        rows.extend(data["resultList"]["result"])
        if len(rows) == data["hitCount"]:
            return rows
        cursor = data["nextCursorMark"]
        time.sleep(0.45)


def write(path, rows):
    with path.open("x", newline="", encoding="utf-8-sig") as f:
        w = csv.DictWriter(f, list(rows[0]))
        w.writeheader()
        w.writerows(rows)


def main(out):
    out.mkdir(parents=True, exist_ok=True)
    papers = {}
    queries = []
    for tag, groups in TOPICS.items():
        q = " AND ".join(
            "(" + " OR ".join(f'TITLE_ABS:"{t}"' for t in g.split("|")) + ")" for g in groups
        )
        q += f" AND FIRST_PDATE:[1900-01-01 TO {CUT}] NOT PUB_TYPE:Review"
        records = fetch(q)
        queries.append(dict(topic=tag, records=len(records), query=q))
        print(tag, len(records), flush=True)
        for r in records:
            doi = (r.get("doi") or "").strip().lower()
            key = doi or r.get("pmid") or (r["source"] + ":" + r["id"])
            tags = set(papers[key]["topics"].split("|")) if key in papers else set()
            tags.add(tag)
            if key not in papers or (not papers[key]["pmcid"] and r.get("pmcid")):
                title = r.get("title", "").strip()
                papers[key] = dict(
                    topics="",
                    title=("'" if title.startswith(("=", "+", "-", "@")) else "") + title,
                    year=r.get("pubYear"),
                    pmcid=r.get("pmcid"),
                    doi=doi,
                    source=r["source"],
                    identifier=r["id"],
                    url="https://europepmc.org/article/" + r["source"] + "/" + r["id"],
                )
            papers[key]["topics"] = "|".join(sorted(tags))
        time.sleep(0.45)
    write(out / "queries.csv", queries)
    write(out / "leads.csv", [papers[k] for k in sorted(papers)])
    print("unique", len(papers))


if __name__ == "__main__":
    main(Path(sys.argv[1]))
