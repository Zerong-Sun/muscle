"""Certify scalar interval-error bounds for frozen, matched archives. No model fitting."""

import argparse
import json
import math
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations
from pathlib import Path

import audit_blend_limits as history
import audit_matched_modalities as views
import dry_replay as replay
import dry_uncertainty as uncertainty
from dry_model_review import TRANSFER

TOL = Fraction(1, 10**10)
METRICS = "ephod-training/endpoint-round-2/metrics.json"
SELECTION = "nested_selection"


def _transfer(rows, labels):
    values = {m: {} for m in (*TRANSFER, SELECTION)}
    for r in rows:
        if (r["protocol"], r["cohort"], r["task_id"]) != (views.STRICT, "matched", views.ENZYME):
            continue
        m, k = r["model"], r["observation_id"]
        if m not in values or k not in labels or k in values[m]:
            raise ValueError("Unknown or duplicate transfer key")
        if labels[k]["fold_id"] != r["fold_id"]:
            raise ValueError("Mismatched transfer fold")
        views._distance(r, labels[k])
        values[m][k] = Fraction(r["prediction"])
    if any(v.keys() != labels.keys() for v in values.values()):
        raise ValueError("Incomplete transfer rows")
    return values


def _read(outputs):
    prior = replay._previous(outputs / "alkaliprotein/dry-diagnostics-2026-12-13")
    obs, identities, groups, rounds, official, checks = replay._read(outputs, prior)
    root = outputs / "alkali-mac-training"
    digest = views._hash(root / METRICS)
    if digest != uncertainty.PINNED[METRICS]:
        raise ValueError("Unverified transfer metrics")
    report = json.loads((root / METRICS).read_text())
    if checks["views_manifest.json"] != report["views_manifest_sha256"]:
        raise ValueError("Different frozen views")
    folder = root / "views"
    labels = views._labels(folder, json.loads((folder / "views_manifest.json").read_text()))
    folds = views._unique(
        (
            r
            for r in report["folds"]
            if r["protocol"] == views.STRICT and r["task_id"] == views.ENZYME
        ),
        "fold_id",
    )
    assignments = list(views._rows(folder / "split_manifest.csv", checks["split_manifest.csv"]))
    uncertainty._folds(labels, assignments, identities, folds)
    path = (root / METRICS).with_name("heldout_predictions.csv")
    table = _transfer(views._rows(path, report["heldout_predictions_sha256"]), labels)
    checks.update(
        transfer_metrics=digest, transfer_predictions=report["heldout_predictions_sha256"]
    )
    for name, model in (
        ("constant", "M0"),
        ("conditions", "M1"),
        ("physchem", "M2"),
        ("esm35", "M3_35M"),
        ("esm150", "M3"),
    ):
        if any(abs(table[name][k] - official[model][k]) > TOL for k in obs):
            raise ValueError("Unexpected change in shared transfer control")
    return obs, groups, rounds, official, table, checks


def _counts(columns):
    """Count exact columns and sub-tolerance differences, rejecting ambiguous chains."""
    unique = list(dict.fromkeys(columns))
    clusters = []
    for x in unique:
        close = [
            [all(abs(a - b) <= TOL for a, b in zip(x, y, strict=True)) for y in cluster]
            for cluster in clusters
        ]
        matches = [i for i, hits in enumerate(close) if any(hits)]
        if len(matches) > 1 or (matches and not all(close[matches[0]])):
            raise ValueError("Non-transitive near-duplicate relation")
        if matches:
            clusters[matches[0]].append(x)
        else:
            clusters.append([x])
    return len(unique), len(clusters)


def _error(x, intervals, weights):
    return sum(w * history._loss(v, band) for v, band, w in zip(x, intervals, weights, strict=True))


def _dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


def _support(x, normal, columns):
    """Every vertex must lie on or above the same supporting plane."""
    level = _dot(x, normal)
    return all(_dot(v, normal) >= level for v in columns)


def _segment(start, end, intervals, weights):
    """Find a candidate supporting plane on a segment via exact slope jumps."""
    steps = defaultdict(int)
    slope = 0
    delta = [y - x for x, y in zip(start, end, strict=True)]
    for x, d, (lo, hi), w in zip(start, delta, intervals, weights, strict=True):
        if not d:
            continue
        jump = w * abs(d)
        if math.isfinite(lo if d > 0 else hi):
            slope -= jump
        for edge in (lo, hi):
            if math.isfinite(edge):
                steps[Fraction(edge - x, d)] += jump
    # A finite endpoint increases the directional derivative by w*abs(d).
    # Both endpoints contribute at a point label. A censored side contributes none.
    for t, jump in sorted(steps.items()):
        slope += jump
        if slope < 0:
            continue
        # An endpoint may start a whole flat stretch of minimizers.
        if not 0 <= t <= 1:
            return None
        point = [x + t * d for x, d in zip(start, delta, strict=True)]
        fraction = Fraction(jump - slope, jump)
        normal = []
        for x, d, (lo, hi), w in zip(point, delta, intervals, weights, strict=True):
            before = (x > hi or (x == hi and d < 0)) - (x < lo or (x == lo and d > 0))
            after = (x > hi or (x == hi and d > 0)) - (x < lo or (x == lo and d < 0))
            normal.append(w * (before + fraction * (after - before)))
        if _dot(delta, normal) != 0:
            raise ValueError("Invalid segment certificate")
        return point, normal
    return None


def _fixed(columns, intervals, weights):
    """An exact certificate across the whole hull is mandatory, even for a segment minimum."""
    ordered = sorted(columns, key=lambda x: _error(x, intervals, weights))
    best = ordered[0]
    normal = [
        w * ((x > hi) - (x < lo)) for x, (lo, hi), w in zip(best, intervals, weights, strict=True)
    ]
    if _support(best, normal, ordered):
        return _error(best, intervals, weights)
    for a, b in combinations(ordered, 2):
        candidate = _segment(a, b, intervals, weights)
        if candidate and _support(*candidate, ordered):
            return _error(candidate[0], intervals, weights)
    # General higher-dimensional faces may need a different certificate.
    raise ValueError("No supporting plane certified the fixed convex minimum")


def _bounds(table, intervals, weights, costs):
    columns = list(table.values())
    exact, distinct = _counts(columns)
    unique = list(dict.fromkeys(columns))
    # Use all exact values for every bound, including numerically close controls.
    fixed = _fixed(unique, intervals, weights)
    relaxed = sum(
        w * max(0, lo - max(row), min(row) - hi)
        for row, (lo, hi), w in zip(zip(*unique, strict=True), intervals, weights, strict=True)
    )
    raw = min(costs[col][0] for col in unique)
    monotone = min(costs[col][1] for col in unique)
    rounded = min(costs[col][2] for col in unique)
    if not (0 <= relaxed <= fixed <= raw and 0 <= monotone <= raw):
        raise ValueError("Incoherent error bounds")
    return {
        "nominal_columns": len(columns),
        "exact_unique_columns": exact,
        "distinct_columns": distinct,
        "best_frozen_mae_pp": float(raw),
        "global_convex_min_pp": float(fixed),
        "per_observation_convex_floor_pp": float(relaxed),
        "best_monotone_min_pp": float(monotone),
        "monotone_min_rounded_9dp_pp": float(rounded),
    }


def run_audit(outputs: Path) -> dict:
    obs, groups, rounds, official, transfer, checks = _read(outputs)
    counts = Counter(row["study_id"] for row in obs.values())
    weights = [Fraction(1, len(counts) * counts[row["study_id"]]) for row in obs.values()]
    intervals = [history._interval(r) for r in obs.values()]
    nested = {SELECTION: transfer.pop(SELECTION)}
    table, costs, stages = {}, {}, {}
    for name, additional in (
        ("original", rounds),
        ("with_matched_ephod", official),
        ("with_transfer", transfer),
        ("with_nested_selection", nested),
    ):
        for method, values in additional.items():
            if method in table or values.keys() != obs.keys():
                raise ValueError("Duplicate column or inconsistent row keys")
            column = tuple(values[k] for k in obs)
            table[method] = column
            if column in costs:
                continue
            tied = tuple(round(v, 9) for v in column)
            raw = _error(column, intervals, weights)
            order = history._monotone_min(column, intervals, weights)
            costs[column] = (raw, order, history._monotone_min(tied, intervals, weights))
        stages[name] = _bounds(table, intervals, weights, costs)
    return {
        "observations": len(obs),
        "studies": len(counts),
        "strict_groups": len(set(groups.values())),
        "predictions_checked": len(table) * len(obs),
        "metric": "study_macro_interval_mae_pp",
        "stages": stages,
        "near_duplicate_tolerance_pp": float(TOL),
        "uses_heldout_labels": True,
        "diagnostic_only": True,
        "sha256": checks,
        "scope": "Cumulative frozen rounds, matched_ephod, local matched transfer and archived "
        "nested selection on the same strict test keys. Near-duplicates are counted across all "
        "rows. Bounds retain original decimal precision. Fixed mixtures are certified with "
        "an exact supporting plane across all vertices. Observation-specific mixtures and "
        "monotone remapping are separate optimistic limits, not validation results.",
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--outputs", type=Path, default=Path("outputs"))
    print(json.dumps(run_audit(parser.parse_args().outputs), indent=2, allow_nan=False))
