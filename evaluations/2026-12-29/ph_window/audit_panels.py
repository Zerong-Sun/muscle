"""Six local matched panels. Run at repository root. Overlap with other stores is expected.
Do not sum these panels with frozen data, v10 or literature counts.
"""

import csv
import hashlib
import json
import math
import sqlite3
from collections import Counter
from pathlib import Path
from statistics import median

BASE = Path("outputs/alkali-mac-training")
DB = BASE / "ephod-training/data/training.sqlite"
REVIEW = BASE / "optimization-v2/source-review"
FORM = Path("properties/sources/v7_form/ph_sec.csv")
hashes = {}


def read(path):
    hashes[str(path)] = hashlib.sha256(path.read_bytes()).hexdigest()
    with path.open(encoding="utf-8-sig", newline="") as fp:
        return list(csv.DictReader(fp, delimiter="\t" if path.suffix == ".tsv" else ","))


def numeric(v):
    try:
        return math.isfinite(float(v))
    except ValueError:
        return False


def audit():
    form = read(FORM)
    assert len(form) == len({(r["material"], r["ph"]) for r in form})
    paired = [r for r in form if numeric(r["post_monomer_pct"]) and numeric(r["recovery_pct"])]
    above = [r for r in paired if float(r["post_monomer_pct"]) > float(r["pre_monomer_pct"])]
    okuda = read(REVIEW / "okuda-fcgriia-p12/soluble_protein.tsv")
    soliris = read(REVIEW / "soliris-eculizumab-celik-2025/matched_readouts.tsv")
    db = sqlite3.connect(DB.resolve().as_uri() + "?mode=ro", uri=True)
    original = set(
        db.execute("""SELECT a.task_id,a.value,b.exposure_ph,b.exposure_duration_h
        FROM evidence_views a JOIN frozen_observations b USING(observation_id)
        JOIN frozen_constructs c ON c.construct_id=a.construct_id
        WHERE a.study_id='10.3390/ph18040579' AND c.construct_name='eculizumab originator'""")
    )
    db.close()
    hashes[str(DB)] = hashlib.sha256(DB.read_bytes()).hexdigest()
    trans = {
        "monomer": "monomer_area",
        "HMW": "high_molecular_weight_area",
        "IgG": "igg_area",
        "LC+HC": "reduced_lc_plus_hc",
    }
    source = {
        (
            trans[r["peak_assignment"]],
            float(r["mean_area_pct"]),
            float(r["stress_pH"]),
            float(r["duration_h"]),
        )
        for r in soliris
        if r["stress_pH"]
    }
    bbody = read(REVIEW / "bbody-paired-panel/assay_readouts.tsv")
    arms = read(REVIEW / "bbody-paired-panel/sample_arms.tsv")
    treated = [r for r in arms if r["matched_control_id"]]
    stats = {}
    for entry in bbody:
        counts = stats.setdefault(entry["axis"], Counter())
        for arm in treated:
            counts["cells"] += 1
            if numeric(entry[arm["sample_id"]]):
                counts["numeric_stressed"] += 1
                if numeric(entry[arm["matched_control_id"]]):
                    counts["numeric_both_sides"] += 1
    nist = read(REVIEW / "nistmab-deamidation/matched_site_observations.tsv")
    zira = read(REVIEW / "zirabev-fda-ph75/paired_readouts.tsv")
    return {
        "PMC12407640_table3": {
            "materials": len({r["material"] for r in form}),
            "numeric_recovery_by_ph": Counter(r["ph"] for r in form if numeric(r["recovery_pct"])),
            "sec_and_recovery_by_ph": Counter(r["ph"] for r in paired),
            "missing_by_reason": Counter(
                r["quality"] for r in form if not numeric(r["post_monomer_pct"])
            ),
            "reported_recovery_above_100": sum(float(r["recovery_pct"]) > 100 for r in form),
            "higher_post_than_pre_sec_monomer": len(above),
            "higher_sec_monomer_despite_recovery_below_100": sum(
                float(r["recovery_pct"]) < 100 for r in above
            ),
            "median_recovery_percent_by_ph": {
                p: median(float(r["recovery_pct"]) for r in form if r["ph"] == p)
                for p in sorted({r["ph"] for r in form})
            },
        },
        "Okuda_soluble": {
            "constructs": len({r["construct"] for r in okuda}),
            "all": len(okuda),
            "positive_time_numeric_by_ph": Counter(
                r["exposure_ph"]
                for r in okuda
                if float(r["exposure_duration_min"]) > 0 and numeric(r["measured_soluble_mg_ml"])
            ),
        },
        "Celik_Soliris": {
            "counts_including_controls": Counter(r["condition"] for r in soliris),
            "exposed_numeric": len(source),
            "overlap_vs_frozen": len(source & original),
            "new_vs_frozen": len(source - original),
        },
        "B_Body": {"arms": len(treated), "outcomes": stats},
        "NISTmAb_10.1021/jasms.5c00457_numeric_comparisons_by_duration_h": Counter(
            r["exposure_duration_h"]
            for r in nist
            if numeric(r["stressed_deamidation_percent"])
            and numeric(r["control_deamidation_percent"])
        ),
        "Zirabev_FDA_761099": {
            "lots": len({r["lot"] for r in zira}),
            "numeric_pairs_by_method": Counter(
                r["method"] for r in zira if numeric(r["day0"]) and numeric(r["day14"])
            ),
        },
        "source_sha256": hashes,
    }


if __name__ == "__main__":
    print(json.dumps(audit(), ensure_ascii=False, indent=2))
