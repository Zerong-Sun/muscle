"""Snapshot searches for retrospective measurements reported in the same study."""

import csv
import json
import re
import time
from pathlib import Path

import requests
import search

HOME = Path("outputs/properties/v10")
CACHE = HOME / "cache" / "20261219v10"
S = Path(__file__).resolve().parent
INDUSTRIAL = (
    "(TITLE:lipase OR TITLE:xylanase OR TITLE:amylase OR TITLE:cellulase OR TITLE:glucosidase"
    " OR TITLE:mannanase OR TITLE:phytase OR TITLE:invertase OR TITLE:cutinase OR TITLE:pectate"
    " OR TITLE:lyase OR TITLE:laccase OR TITLE:glucanase OR TITLE:isomerase OR TITLE:esterase"
    " OR TITLE:glucoamylase OR TITLE:glucosyltransferase OR TITLE:pectinase OR TITLE:pullulanase"
    " OR TITLE:PETase OR TITLE:amylosucrase OR TITLE:transaminase OR TITLE:dehydrogenase)"
)
TIME = '("half-life" OR "half-lives")'
SCAN = '("Tm" OR "DSF" OR "DSC" OR "melting temperature" OR "nanoDSF")'
VAR = "(mutant OR mutants OR variant OR variants)"
QUERIES = {
    "half": f"{TIME} AND {INDUSTRIAL} AND thermostability AND {VAR} AND {SCAN}",
    "decrease": f'{TIME} AND {INDUSTRIAL} AND (thermostability OR "thermal stability") AND '
    '("decreased stability" OR "shorter" OR "lower thermostability" OR '
    '"less thermostable" OR "reduced thermostability") AND ' + VAR,
    "scan": f'{TIME} AND {SCAN} AND (TITLE:thermostability OR TITLE:"thermal stability") '
    'AND ("thermal inactivation" OR "residual activity") AND ' + VAR,
    "assay": f'{TIME} AND (TITLE:"thermal inactivation" OR TITLE:"thermostabilization" OR '
    'TITLE:"thermal adaptation" OR TITLE:"kinetic stability") AND enzyme AND ' + VAR,
}


def write(filename, rows):
    with (S / filename).open("w", newline="") as fp:
        writer = csv.DictWriter(fp, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def discover():
    CACHE.mkdir(parents=True, exist_ok=True)
    records = {}
    queries = []
    old = set()
    for folder in ("v6_literature", "v8_external", "v9_external"):
        with (S.parent / folder / "papers.csv").open() as fp:
            old.update(r["pmcid"] for r in csv.DictReader(fp))
    for key, q in QUERIES.items():
        filename = CACHE / (key + ".json")
        query = "OPEN_ACCESS:Y AND SRC:MED AND (" + q + ') NOT PUB_TYPE:"Review"'
        if not filename.exists():
            for retry in range(4):
                r = requests.get(
                    "https://www.ebi.ac.uk/europepmc/webservices/rest/search",
                    params={"query": query, "pageSize": 500, "format": "json"},
                    timeout=60,
                )
                if r.ok:
                    break
                time.sleep(2**retry)
            r.raise_for_status()
            d = r.json()
            assert d["request"]["queryString"] == query
            filename.write_text(json.dumps(d))
            time.sleep(0.6)
        data = json.loads(filename.read_text())
        assert data["request"]["queryString"] == query
        matches = data["resultList"]["result"]
        queries.append(dict(topic=key, query=query, hits=data["hitCount"], returned=len(matches)))
        print(key, len(matches), data["hitCount"], flush=True)
        for r in matches:
            pm = r.get("pmcid")
            if not pm or not r.get("doi") or not r.get("pmid"):
                continue
            rec = records.setdefault(
                pm,
                dict(
                    pmcid=pm,
                    pmid=r["pmid"],
                    title=r["title"],
                    doi=r["doi"].lower(),
                    topics=[],
                    previous=pm in old,
                ),
            )
            rec["topics"].append(key)
    write("queries.csv", queries)
    (CACHE / "hits.json").write_text(json.dumps({r["pmid"]: r for r in records.values()}, indent=2))
    filtered = [
        r
        for r in records.values()
        if not r["previous"]
        and not re.search(
            search.EXCLUDE
            + (
                "|galactosidase|lactase|lysozyme|drug|virus|oncogen|inflammation"
                "|vaccin|antitumor|immuno|Staphyl|amyloid|Clostridium difficile|"
                "chitinase|phage|tumor|antibod|mycobacter|Escherichia coli O|det"
                "ox|radiation|yeast display|lysin|protease|Fc |lytic enzyme|biof"
                "ilm|hydrolase domain|editorial|deaminase|malignant|peptidase|ly"
                "sostaphin"
            ),
            r["title"],
            re.I,
        )
    ]
    print(
        "unique",
        len(records),
        "previous",
        sum(r["previous"] for r in records.values()),
        "remaining",
        len(filtered),
    )
    for i, r in enumerate(filtered):
        print(i, r["pmcid"][3:], r["title"][:97])
    return filtered


if __name__ == "__main__":
    discover()
    selection = S / "candidates.txt"
    if selection.exists():
        search.pmc(CACHE / "metadata", selection.read_text().split())
