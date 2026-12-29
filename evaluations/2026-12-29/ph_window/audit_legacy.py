"""Audit the local frozen AlkaliProtein SQLite snapshot. Run from the repository root."""

import csv
import hashlib
import json
import sqlite3
from collections import Counter
from pathlib import Path

BASE = Path("outputs/alkali-mac-training")
DB = BASE / "ephod-training/data/training.sqlite"
YAN = (
    BASE / "optimization-v2/source-review/yan-igg1-ph85-sites/alkaline_deamidation_time_series.tsv"
)

# Positive list of non-enzyme labels within the historical P and C endpoint registry.
# ZEO1 is reported in a heat-treated yeast lysate, kept apart from purified-protein data.
IN_SCOPE = {
    "insulin",
    "serum_albumin",
    "ovalbumin",
    "therapeutic_IgG",
    "monellin",
    "GFP",
    "yeast_ZEO1",
}
OUT_OF_SCOPE = {
    "A1_aspartic_protease",
    "C1_cysteine_protease",
    "S1_serine_protease",
    "ribonuclease_A",
    "yeast_CRS1",
    "GH5",
}


def counts(rows, col):
    return dict(sorted(Counter(r[col] or "(missing)" for r in rows).items()))


def describe(rows):
    arms = {(r["study_id"], r["construct_id"], r["exposure_id"]) for r in rows}
    return {
        "rows": len(rows),
        "studies": len({r["study_id"] for r in rows}),
        "construct_ids": len({r["construct_id"] for r in rows}),
        "study_construct_exposure_keys": len(arms),
        "old_model_eligible": sum(int(r["model_eligible"]) for r in rows),
        "by_study": counts(rows, "study_id"),
        "by_endpoint": counts(rows, "subendpoint"),
        "by_family": counts(rows, "family_id"),
        "by_label": counts(rows, "label_kind"),
        "by_sequence_status": counts(rows, "sequence_status"),
        "by_readout_state": counts(rows, "measurement_state"),
        "by_old_layer": counts(rows, "evidence_layer"),
        "by_numeric_ph": counts(rows, "exposure_ph")
        if all(r["exposure_ph"] for r in rows)
        else None,
    }


def yan_overlap(rows):
    """Match study-internal material, source residue label, exposure day and value."""
    frozen = Counter(
        (
            r["construct_name"].removeprefix("Yan2018_"),
            json.loads(r["site_measurements_json"])[0]["reported_site"],
            float(r["exposure_duration_h"]) / 24,
            float(r["value"]),
        )
        for r in rows
        if r["study_id"] == "10.1080/19420862.2018.1478646"
    )
    with YAN.open(encoding="utf-8-sig", newline="") as fp:
        review = list(csv.DictReader(fp, delimiter="\t"))
    reported = Counter()
    controls = set()
    for r in review:
        if r["status"] != "reported":
            continue
        key = (r["material"], r["author_residue"])
        reported[(*key, float(r["exposure_days"]), float(r["deamidation_percent"]))] += 1
        controls.add((*key, 0, float(r["unstressed_percent"])))
    extracted = reported + Counter(controls)
    return {
        "time_cells": len(review),
        "reported_treated": reported.total(),
        "unique_reported_controls": len(controls),
        "in_frozen": frozen.total(),
        "matched": (frozen & extracted).total(),
        "new_vs_frozen": (extracted - frozen).total(),
        "unmatched_frozen": (frozen - extracted).total(),
    }


def audit():
    db = sqlite3.connect(DB.resolve().as_uri() + "?mode=ro", uri=True)
    db.row_factory = sqlite3.Row
    rows = db.execute("""
        SELECT a.*, b.exposure_ph, b.exposure_duration_h, b.exposure_temperature_c,
               b.site_measurements_json, c.construct_name
          FROM evidence_views a
          JOIN frozen_observations b USING(observation_id)
          JOIN frozen_constructs c ON c.construct_id=a.construct_id
    """).fetchall()
    supplemental = db.execute("SELECT * FROM supplemental_reference_evidence").fetchall()
    n = db.execute("SELECT count(*) FROM frozen_observations").fetchone()[0]
    db.close()
    if len(rows) != n or len({r["observation_id"] for r in rows}) != n:
        raise ValueError("The observation join is incomplete or ambiguous")
    pc = [r for r in rows if r["component"] in ("P", "C")]
    if {r["family_id"] for r in pc} != IN_SCOPE | OUT_OF_SCOPE:
        raise ValueError("The family list has changed; reassess which rows are non-enzymatic")
    scope = [r for r in pc if r["family_id"] in IN_SCOPE]
    timed = [
        r
        for r in scope
        if r["label_kind"] == "point"
        and r["value"] is not None
        and r["exposure_ph"] is not None
        and r["exposure_temperature_c"] is not None
        and r["exposure_duration_h"] is not None
        and float(r["exposure_duration_h"]) > 0
    ]
    return {
        "input_sha256": {str(p): hashlib.sha256(p.read_bytes()).hexdigest() for p in (DB, YAN)},
        "all_rows": n,
        "all_by_domain": counts(rows, "domain"),
        "old_eligible_by_domain": counts([r for r in rows if r["model_eligible"]], "domain"),
        "all_physical_or_chemical": len(pc),
        "excluded_by_family": counts(
            [r for r in pc if r["family_id"] in OUT_OF_SCOPE], "family_id"
        ),
        "non_enzyme_physical_or_chemical": describe(scope),
        "point_with_ph_temp_and_positive_duration": describe(timed),
        "timed_point_by_ph": counts(timed, "exposure_ph"),
        "timed_point_by_task": counts(timed, "task_id"),
        "yan_2018_overlap": yan_overlap(scope),
        "supplemental_by_source": counts(supplemental, "source_file"),
        "supplemental_by_label": counts(supplemental, "label_kind"),
    }


if __name__ == "__main__":
    print(json.dumps(audit(), ensure_ascii=False, indent=2))
