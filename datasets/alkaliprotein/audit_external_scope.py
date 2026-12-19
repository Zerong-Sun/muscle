"""Audit coverage and constant-error floors in the 2026-12-09 retrospective archive."""

import argparse
import csv
import json
import math
import re
from collections import Counter, defaultdict
from hashlib import sha256
from io import StringIO
from pathlib import Path
from statistics import fmean, median

MANIFEST_SHA256 = "60cec933dba0a12e0458d9e698d878ac94a45eb79144ae2ca79140d8072e0a20"
MAIN = "alkaliprotein_external_test.csv"
FROZEN = "frozen_enzyme_test.csv"
ENZYME = "enzyme_residual_activity_after_alkali"
DOMAINS = ("physical", "chemical", "functional")
EXPOSURE = (
    "pH",
    "NaOH_M",
    "temperature_C",
    "temperature_reported",
    "formulation",
    "starting_concentration",
    "minutes_per_cycle",
    "reported_cycle",
    "prior_contacts",
)
IDENTITY = ("study_group", "sequence_sha256", "construct")
BLI = re.compile(r"(?<![a-z])bli(?![a-z])|bio[ -]?layer interferometry", re.I)


def _read_inputs(directory):
    # Only the three inputs used here are required. Never open paths supplied by the manifest.
    manifest = (directory / "checksums.sha256").read_bytes()
    if sha256(manifest).hexdigest() != MANIFEST_SHA256:
        raise ValueError("Unexpected external archive manifest")
    listed = {}
    for line in manifest.decode().splitlines():
        digest, name = line.split(maxsplit=1)
        if name in listed:
            raise ValueError("Duplicate file in archive manifest")
        listed[name] = digest
    inputs = {}
    for name in ("README_zh.md", MAIN, FROZEN):
        data = (directory / name).read_bytes()
        if sha256(data).hexdigest() != listed.get(name):
            raise ValueError(f"Checksum mismatch for {name}")
        inputs[name] = data.decode("utf-8-sig")
    return inputs


def _table(text):
    reader = csv.DictReader(StringIO(text, newline=""), strict=True)
    fields = reader.fieldnames
    if not fields or len(set(fields)) != len(fields):
        raise ValueError("Missing or duplicate column names")
    result = {}
    for row in reader:
        if None in row or None in row.values():
            raise ValueError("Malformed observation row")
        key = row["observation_id"]
        if not key.strip() or key in result:
            raise ValueError("Missing or duplicate observation ID")
        if not all(row[k].strip() for k in (*IDENTITY, "source_id", "condition_group")):
            raise ValueError("Incomplete observation identity")
        chain = row["sequence"].encode("ascii")
        if (
            not chain
            or len(chain) != int(row["length_aa"])
            or (sha256(chain).hexdigest() != row["sequence_sha256"])
        ):
            raise ValueError("Chain identity mismatch")
        result[key] = row
    return result


def _constant_floor(intervals):
    # d(c,[l,u]) = (|c-l| + |c-u| - (u-l)) / 2. Every point between
    # the two central endpoints is optimal. Report their midpoint as one choice.
    endpoints = sorted(x for pair in intervals for x in pair)
    c = median(endpoints)
    return (
        c,
        fmean(max(lo - c, c - hi, 0.0) for lo, hi in intervals),
        endpoints[len(intervals) - 1 : len(intervals) + 1],
    )


def _frozen_summary(main, subset):
    expected = {k: r for k, r in main.items() if r["model_task"] == ENZYME}
    if not subset or expected != subset:
        raise ValueError("Frozen enzyme rows must equal the complete matching subset")
    rows = list(subset.values())
    fixed = (*IDENTITY, *EXPOSURE, "source_id", "assay", "denominator")
    if any(len({r[k] for r in rows}) != 1 for k in fixed):
        raise ValueError("Frozen inputs vary beyond exposure duration")
    times, points, intervals = set(), [], []
    for r in rows:
        if (r["domain"], r["endpoint"], r["unit"], r["reading_unit"]) != (
            "functional",
            "Residual enzyme activity",
            "%",
            "%",
        ):
            raise ValueError("Unexpected enzyme endpoint or units")
        time, lo, y, hi = (
            float(r[k]) for k in ("duration_h", "reading_min", "value", "reading_max")
        )
        if not all(map(math.isfinite, (time, lo, y, hi))) or time < 0 or not lo <= y <= hi:
            raise ValueError("Invalid duration or reading interval")
        times.add(time)
        points.append((y, y))
        intervals.append((lo, hi))
    if len(times) != len(rows):
        raise ValueError("Expected distinct exposure durations")
    point, point_mae, _ = _constant_floor(points)
    center, interval_mae, optima = _constant_floor(intervals)
    return {
        "rows": len(rows),
        "studies": len({r["study_group"] for r in rows}),
        "sequences": len({r["sequence_sha256"] for r in rows}),
        "distinct_times": len(times),
        "point_constant_pct": point,
        "point_mae_floor_pp": point_mae,
        "interval_constant_pct": center,
        "interval_optima_pct": optima,
        "interval_mae_floor_pp": interval_mae,
        "scope": "Best constant chosen after observing all labels. This bounds equal-weight "
        "error only when identical inputs omit duration. Reading ranges describe digitization "
        "uncertainty. No model, blind-test or cross-family performance is estimated.",
    }


def run_audit(directory: Path) -> dict:
    inputs = _read_inputs(directory)
    main, subset = _table(inputs[MAIN]), _table(inputs[FROZEN])
    rows = list(main.values())
    cohorts = Counter(r["cohort"] for r in rows)
    retrospective = cohorts["retrospective_external_measurement"]
    if len(rows) != 64 or retrospective != len(rows) or len(subset) != 7:
        raise ValueError("Unexpected retrospective archive coverage")
    groups = defaultdict(set)
    for r in rows:
        if r["domain"] not in DOMAINS:
            raise ValueError("Unknown measurement domain")
        key = tuple(r[k] for k in (*IDENTITY, "condition_group", *EXPOSURE, "duration_h"))
        groups[key].add(r["domain"])

    def matched(*domains):
        return sum(set(domains) <= present for present in groups.values())

    return {
        "manifest_sha256": MANIFEST_SHA256,
        "verified_files": list(inputs),
        "rows": len(rows),
        "studies": len({r["study_group"] for r in rows}),
        "sequences": len({r["sequence_sha256"] for r in rows}),
        "retrospective_rows": retrospective,
        "prospective_rows": len(rows) - retrospective,
        "domain_rows": dict(Counter(r["domain"] for r in rows)),
        "matched_groups": len(groups),
        "all_three_domain_groups": matched(*DOMAINS),
        "physical_chemical_groups": matched("physical", "chemical"),
        "physical_functional_groups": matched("physical", "functional"),
        "chemical_functional_groups": matched("chemical", "functional"),
        "bli_rows": sum(
            any(BLI.search(r[k]) for k in ("model_task", "endpoint", "assay")) for r in rows
        ),
        "frozen_enzyme": _frozen_summary(main, subset),
        "scope": "Groups match study, construct, chain and reported exposure, including duration. "
        "A shared condition does not establish a shared aliquot. BLI counts explicit method "
        "mentions only. Cohort status follows archive annotations.",
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--directory", required=True, type=Path)
    print(json.dumps(run_audit(parser.parse_args().directory), indent=2, allow_nan=False))
