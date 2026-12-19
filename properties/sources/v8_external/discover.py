"""Targeted PubMed and PMC searches. Use repository v6 client with its NCBI_SKILLS env."""

import json
import re
from pathlib import Path

import search

HOME = Path("outputs/properties/v8")
CACHE = HOME / "cache" / "20261218v8"
QUERIES = {
    "storage": (
        '(in-use[tiab] OR "extended stability"[tiab] OR "physicochemical '
        'stability"[tiab] OR "physicochemical and biological stability"[tiab]) AND '
        "(biosimilar[tiab] OR antibody[tiab] OR antibodies[tiab]) AND (stability[ti]"
        " OR stability[tiab])"
    ),
    "activity": (
        "(monoclonal[tiab] OR biosimilar[tiab]) AND (binding[tiab] OR ELISA[tiab] OR"
        " potency[tiab]) AND (stability[ti]) AND (storage[tiab] OR bags[tiab] OR "
        "diluted[tiab])"
    ),
    "paired": (
        '("half-life"[tiab] OR "half-lives"[tiab] OR "thermal inactivation"[tiab]) '
        'AND ("melting temperature"[tiab] OR "melting temperatures"[tiab] OR '
        '"Tm"[tiab]) AND (thermostability[tiab] OR thermostable[tiab]) AND '
        "(enzyme[tiab] OR enzymes[tiab])"
    ),
    "thermal": (
        '("half-life"[tiab] OR "half-lives"[tiab]) AND (thermostability[ti] OR '
        '"thermal stability"[ti]) AND (phytase[ti] OR glucosidase[ti] OR laccase[ti]'
        " OR mannanase[ti] OR cutinase[ti] OR pectinase[ti] OR pullulanase[ti] OR "
        "invertase[ti])"
    ),
}
if __name__ == "__main__":
    search.QUERIES = QUERIES
    candidates = search.search(CACHE)
    matched = [
        r
        for r in candidates.values()
        if r["pmcid"] and r["doi"] and not re.search(search.EXCLUDE, r["title"], re.I)
    ]
    (CACHE / "short.json").write_text(json.dumps(matched, indent=2))
    print("short", len(matched), flush=True)
    # Freely chosen snapshot IDs are immutable. Never reselect by search result position.
    selection = Path(__file__).with_name("candidates.txt")
    assert len(set(selection.read_text().split())) == 77
    search.pmc(CACHE / "metadata", selection.read_text().split())
