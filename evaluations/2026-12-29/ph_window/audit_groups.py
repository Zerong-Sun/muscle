"""Offline audit from the project root. Count panel keys, not independent proteins."""

import csv
import json
import sqlite3
import sys
from collections import Counter, defaultdict
from pathlib import Path

import duckdb
from audit_legacy import DB, IN_SCOPE

V10 = Path("outputs/properties/v10/local/properties.duckdb")
REV = Path("outputs/alkali-mac-training/optimization-v2/source-review")

# study, material, arm, pH, T, hours, outcome domain, value
QUERIES = {
    "analytical": """select study_id,material,group_key,ph,temperature_c,duration_h,domain,magnitude
from analytical where domain in ('chemical','physical') and quality='reported' and relation='='
and material in ('trastuzumab','dostarlimab')""",
    "literature_readouts": """
select doi,material,arm,ph,temperature_c,duration_h,domain,magnitude
from literature_readouts where domain='chemical' and doi='10.1007/s11095-025-03825-3'""",
    "v6_chem_readouts": """
select study_id,material,arm,ph,temperature_c,duration_h,channel,magnitude
from v6_chem_readouts join v6_chemistry using(pmcid,material,arm)
where pmcid='PMC3260267' and channel='chemical' and relation='=' and quality='reported'""",
    "v6_three_readouts": """
select study_id,material,arm,ph,temperature_c,duration_h,'physical',sec_monomer_pct
from v6_three_readouts where pmcid='PMC3260267' and sec_relation='=' and quality='reported'""",
    "v7_chem_readouts": """
select doi,material,arm,ph,temperature_c,duration_h,domain,magnitude
from v7_chem_readouts join v7_chem_arms using(pmcid,arm_id)
where pmcid='PMC11225922' and domain in ('chemical','physical')
and relation='=' and quality='reported'""",
    "v7_form_readouts": """
select doi,material,arm,ph,temperature_c,duration_h,channel,value
from v7_form_readouts join v10_catalog using(pmcid)
where pmcid='PMC8811765' and channel in ('chemical','physical') and quality='reported'""",
    "v8_form_monomer": """
select doi,material,arm,ph,temperature_c_or_RT,hour,'physical',sec_monomer_pct
from v8_form_monomer join v10_catalog using(pmcid)
where pmcid='PMC11343937' and quality='reported'""",
    "variant_confirmation": """
select study_id,variant_no,variant_no,ph,temperature_c,duration_h,'chemical',
unnest([n28_increase_raw,n30_increase_raw]) from variant_confirmation""",
}


def numeric(s):
    try:
        return float(s)
    except (ValueError, TypeError):
        return None


def side(ph):
    return "acid" if ph <= 6 else "base" if ph >= 8 else "middle"


def read_tsv(path):
    with path.open(newline="", encoding="utf-8-sig") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def gather():
    db = sqlite3.connect(DB.resolve().as_uri() + "?mode=ro", uri=True)
    for study, material, arm, ph, t, h, c, task, val, fam in db.execute("""
 select a.study_id,a.construct_id,a.exposure_id,b.exposure_ph,b.exposure_temperature_c,
 b.exposure_duration_h,a.component,a.task_id,a.value,a.family_id
 from evidence_views a join frozen_observations b using(observation_id)
 where a.component in ('P','C') and a.label_kind='point'"""):
        if fam in IN_SCOPE and not task.startswith("igg_ice_"):
            yield (
                "frozen",
                study,
                material,
                arm,
                ph,
                t,
                h,
                {"P": "physical", "C": "chemical"}[c],
                val,
            )
    db.close()
    db = duckdb.connect(str(V10), read_only=True)
    for src, sql in QUERIES.items():
        for row in db.execute(sql).fetchall():
            yield src, *row
    db.close()
    for r in read_tsv(REV / "okuda-fcgriia-p12/soluble_protein.tsv"):
        yield (
            "soluble_protein",
            "10.1093/jb/mvag023",
            r["construct"],
            "soluble",
            r["exposure_ph"],
            r["exposure_temperature_c"],
            float(r["exposure_duration_min"]) / 60,
            "physical",
            r["measured_soluble_mg_ml"],
        )
    bb = REV / "bbody-paired-panel"
    for a in read_tsv(bb / "sample_arms.tsv"):
        if a["role"] == "unstressed_control":
            continue
        for r in read_tsv(bb / "assay_readouts.tsv"):
            if r["axis"] in ("physical_integrity", "chemical_integrity"):
                yield (
                    "bbody",
                    a["study_doi"],
                    "B-Body",
                    a["sample_id"],
                    a["nominal_exposure_ph"],
                    a["exposure_temperature_c"],
                    a["exposure_duration_h"],
                    r["axis"].split("_")[0],
                    r[a["sample_id"]],
                )


def report(rows):
    return dict(
        groups=len(rows),
        studies=len({r["study"] for r in rows}),
        materials=len({(r["study"], r["material"]) for r in rows}),
        physical=sum(r["physical"] for r in rows),
        chemical=sum(r["chemical"] for r in rows),
        groups_physical=sum(r["physical"] > 0 for r in rows),
        groups_chemical=sum(r["chemical"] > 0 for r in rows),
        both=sum(min(r["physical"], r["chemical"]) > 0 for r in rows),
    )


def main(out):
    groups = defaultdict(Counter)
    sources = defaultdict(set)
    for src, study, material, arm, ph, t, h, domain, y in gather():
        ph, t, h, y = map(numeric, (ph, t, h, y))
        if None in (ph, t, h, y) or h <= 0:
            continue
        key = (study, str(material), str(arm), ph, t, h)
        groups[key][domain] += 1
        sources[key].add(src)
    rows = []
    for key, c in sorted(groups.items()):
        study, material, arm, ph, t, h = key
        rows.append(
            dict(
                study=study,
                material=material,
                arm=arm,
                ph=ph,
                temperature_c=t,
                hours=h,
                partition=side(ph),
                physical=c["physical"],
                chemical=c["chemical"],
                sources="|".join(sorted(sources[key])),
            )
        )
    out.mkdir(parents=True, exist_ok=True)
    with (out / "groups.csv").open("x", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    selected = [r for r in rows if r["partition"] != "middle"]
    print(
        json.dumps(
            dict(
                all=report(rows),
                selected=report(selected),
                by_partition={
                    s: report([r for r in rows if r["partition"] == s])
                    for s in ("acid", "base", "middle")
                },
                extremes={
                    s: report([r for r in rows if test(r["ph"])])
                    for s, test in [("pH<=4", lambda x: x <= 4), ("pH>=10", lambda x: x >= 10)]
                },
                by_source={
                    s: report([r for r in selected if r["study"] == s])
                    for s in sorted({r["study"] for r in selected})
                },
            ),
            indent=2,
        )
    )


if __name__ == "__main__":
    main(Path(sys.argv[1]))
