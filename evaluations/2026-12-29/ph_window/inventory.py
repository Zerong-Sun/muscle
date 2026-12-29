"""Reconcile the saved search, curated papers, local groups and catalog counts."""

import csv
import hashlib
import json
from collections import Counter, defaultdict
from pathlib import Path

import duckdb
from audit_groups import V10

ROOT = Path(__file__).parent


def read(path):
    with (ROOT / path).open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def search(db):
    queries = read("queries.csv")
    leads = read("leads.csv")
    counts = Counter(t for r in leads for t in r["topics"].split("|"))
    raw = {r["topic"]: int(r["records"]) for r in queries}
    assert counts <= Counter(raw)
    keys = {r["doi"] or (r["source"], r["identifier"]) for r in leads}
    assert len(keys) == len(leads)
    cat = db.execute("select lower(doi),pmcid,pmid from v10_catalog").fetchall()
    doi, pmc, pmid = [set(x for x in group if x) for group in zip(*cat, strict=True)]
    overlap = [
        r
        for r in leads
        if r["doi"] in doi
        or r["pmcid"] in pmc
        or (r["source"] == "MED" and r["identifier"] in pmid)
    ]
    primary = read("primary/papers.csv")
    selected = set(r["doi"].lower() for r in primary)
    return dict(
        raw=sum(raw.values()),
        raw_by_topic=raw,
        by_topic=counts,
        unique=len(leads),
        with_pmcid=sum(bool(r["pmcid"]) for r in leads),
        with_doi=sum(bool(r["doi"]) for r in leads),
        by_source=Counter(r["source"] for r in leads),
        v10_overlap=len(overlap),
        nonmatching_with_pmcid=sum(bool(r["pmcid"]) and r not in overlap for r in leads),
        primary_in_search=len(selected & keys),
        primary_tables=len(primary),
        primary_studies=len(selected),
        primary_value_locations=len(read("primary/cells.csv")),
        secondary_panel_pmcs_in_catalog=sorted(
            {"PMC12407640", "PMC12736099", "PMC10025429", "PMC13339084", "PMC12642396"} & pmc
        ),
    )


def groups():
    out = {}
    for side in ("acid", "base", "both"):
        g = [
            r
            for r in read("groups.csv")
            if r["partition"] == side or (side == "both" and r["partition"] != "middle")
        ]
        phs = defaultdict(set)
        for r in g:
            phs[(r["study"], r["material"])].add(r["ph"])
        out[side] = dict(
            by_ph=Counter(r["ph"] for r in g),
            n_ph_per_study_material=Counter(len(p) for p in phs.values()),
            per_domain_materials={
                c: len({(r["study"], r["material"]) for r in g if int(r[c])})
                for c in ("physical", "chemical")
            },
            multi_ph_studies=Counter(k[0] for k, p in phs.items() if len(p) > 1),
        )
    return out


def inventory():
    db = duckdb.connect(str(V10), read_only=True)
    counts = {
        t: db.execute(f"select count(*) from {t}").fetchone()[0]
        for t in [
            "assays",
            "analytical",
            "thermal",
            "stability",
            "multi_ph",
            "v10_catalog",
            "literature_readouts",
            "v6_chem_readouts",
            "v7_chem_readouts",
            "v7_form_readouts",
            "v7_form_ph_thermal",
            "v7_form_ph_sec",
            "v8_form_monomer",
            "v8_form_graph",
            "v9_form_paired",
        ]
    }
    counts["multi_ph_cross_bins"], counts["cross_bin_unique_child_hashes"] = db.execute(
        "select count(*),count(distinct child_hash) from multi_ph where ph_min<=6 and ph_max>=8"
    ).fetchone()
    counts["rt_held_out"] = db.execute("""select count(*) from v8_form_monomer
        where temperature_c_or_RT='RT' and quality='reported'
        and cast(hour as double)>0 and cast(ph as double)<=6""").fetchone()[0]
    with V10.open("rb") as f:
        result = dict(
            v10_sha256=hashlib.file_digest(f, "sha256").hexdigest(),
            catalog=counts,
            search=search(db),
            groups=groups(),
        )
    db.close()
    return result


if __name__ == "__main__":
    print(json.dumps(inventory(), indent=2))
