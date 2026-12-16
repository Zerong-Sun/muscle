"""Outcome-aware bounds on frozen enzyme errors. No fitted weights or mappings are returned."""

import argparse
import csv
import hashlib
import json
import math
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import accumulate
from pathlib import Path

TASK = "enzyme_residual_activity_after_alkali"
MODELS = ("condition_baseline", "esm35_baseline", *(f"round_{i}" for i in range(1, 9)))


def _read_inputs(outputs):
    root = outputs / "alkali-mac-training"
    rounds = root / "optimization-v2/rounds"
    views = root / "views"
    hashes = {}

    def checked(path, expected=None):
        digest = hashlib.sha256(path.read_bytes()).hexdigest()
        if expected is not None and digest != expected:
            raise ValueError(f"SHA-256 mismatch for {path.name}")
        hashes[path.name] = digest
        return path

    report = json.loads(checked(rounds / "report.json").read_text())
    manifest = json.loads(
        checked(views / "views_manifest.json", report["frozen_views_sha256"]).read_text()
    )

    def table(name):
        info = manifest["tables"][name]
        with checked(views / name, info["sha256"]).open(newline="") as stream:
            rows = list(csv.DictReader(stream))
        if len(rows) != info["rows"]:
            raise ValueError("Frozen view count mismatch")
        return rows

    observations = {}
    for row in table("observations.csv"):
        if row["task_id"] != TASK or row["model_eligible"] != "true":
            continue
        oid = row["observation_id"]
        if oid in observations or row["unit"] != "percent":
            raise ValueError("Duplicate or incompatible observation")
        observations[oid] = row
    threshold = str(manifest["split_audit"]["primary_threshold_pct"])
    groups = _heldout_groups(table("split_manifest.csv"), observations, threshold)
    path = checked(rounds / "heldout_predictions.csv", report["prediction_sha256"])
    with path.open(newline="") as stream:
        predictions = _predictions(csv.DictReader(stream), observations, groups)
    return observations, groups, predictions, report["results"], hashes


def _heldout_groups(rows, observations, threshold):
    groups, folds, seen = {}, {}, set()
    for row in rows:
        oid = row["observation_id"]
        if (
            oid not in observations
            or row["protocol"] != "joint_strict"
            or row["identity_threshold_pct"] != threshold
        ):
            continue
        fold, group = row["fold_id"], row["group_id"]
        if (
            not fold
            or not group
            or (oid, fold) in seen
            or row["partition"] != "development"
            or row["construct_id"] != observations[oid]["construct_id"]
        ):
            raise ValueError("Invalid or repeated strict assignment")
        seen.add((oid, fold))
        if row["assignment"] == "test":
            if oid in groups or row["scorable"] != "true" or folds.setdefault(fold, group) != group:
                raise ValueError("Invalid strict test membership")
            groups[oid] = group
    if groups.keys() != observations.keys() or len(folds) != len(set(groups.values())):
        raise ValueError("Incomplete strict holdout")
    return groups


def _interval(row):
    kind = row["label_kind"]
    if kind == "point":
        return (Fraction(row["value"]),) * 2
    lower = Fraction(row["lower"])
    if kind == "right_censored" and not row["upper"]:
        return lower, math.inf
    if kind == "interval" and lower <= Fraction(row["upper"]):
        return lower, Fraction(row["upper"])
    raise ValueError("Unsupported interval")


def _predictions(rows, observations, groups):
    values = {name: {} for name in MODELS}
    for row in rows:
        name, oid = row["model"], row["observation_id"]
        if name not in values or oid not in observations or oid in values[name]:
            raise ValueError("Unknown or duplicate prediction")
        obs = observations[oid]
        if (
            groups[oid] != row["group_id"]
            or any(obs[k] != row[k] for k in ("construct_id", "study_id"))
            or any(
                Fraction(row[k]) != Fraction(obs["exposure_" + v])
                for k, v in (
                    ("pH", "ph"),
                    ("hours", "duration_h"),
                    ("temperature_c", "temperature_c"),
                )
            )
        ):
            raise ValueError("Held-out identity mismatch")
        label = _interval(obs)
        upper = math.inf if row["upper"] == "inf" else Fraction(row["upper"])
        if (Fraction(row["lower"]), upper) != label:
            raise ValueError("Interval mismatch")
        value = Fraction(row["prediction"])
        if not math.isclose(
            _loss(value, label), float(row["interval_error_pp"]), rel_tol=0, abs_tol=1e-10
        ):
            raise ValueError("Inconsistent frozen interval error")
        values[name][oid] = value
    if any(v.keys() != observations.keys() for v in values.values()):
        raise ValueError("Incomplete frozen predictions")
    return values


def _loss(value, interval):
    lo, hi = interval
    return max(0, lo - value, value - hi)


def _monotone_min(scores, intervals, weights):
    """A piecewise-linear minimum occurs at finite label edges. Keep costs only.

    Equal scores must move as a block. For each new block, the preceding value
    may lie at any edge up to the current one, hence the running minimum.
    """
    edges = sorted({x for pair in intervals for x in pair if math.isfinite(x)})
    blocks = defaultdict(list)
    for i, score in enumerate(scores):
        blocks[score].append(i)
    costs = [0] * len(edges)
    for score in sorted(blocks):
        costs = [
            prefix + sum(weights[i] * _loss(edge, intervals[i]) for i in blocks[score])
            for edge, prefix in zip(edges, accumulate(costs, min), strict=True)
        ]
    return min(costs)


def _convex_bounds(columns, intervals, weights):
    """Certify the global optimum only if a supporting plane is tight on the hull."""

    def error(column):
        return sum(w * _loss(p, y) for p, y, w in zip(column, intervals, weights, strict=True))

    rows = list(zip(*columns, strict=True))
    relaxed = sum(
        w * max(0, lo - max(row), min(row) - hi)
        for row, (lo, hi), w in zip(rows, intervals, weights, strict=True)
    )
    best = min(columns, key=error)
    # Every convex combination lies above this affine minorant of the loss.
    # If all vertex directional products are nonnegative, no blend beats best.
    slope = [
        w * ((x > hi) - (x < lo)) for x, (lo, hi), w in zip(best, intervals, weights, strict=True)
    ]
    for column in columns:
        if sum(g * (x - y) for g, x, y in zip(slope, column, best, strict=True)) < 0:
            raise ValueError("Global minimum not certified by the vertex bound")
    return relaxed, error(best)


def run_audit(outputs: Path) -> dict:
    """Recompute study-macro interval MAE bounds on archived decimal values only."""
    obs, groups, predictions, report, hashes = _read_inputs(outputs)
    counts = Counter(row["study_id"] for row in obs.values())
    if set(report) != set(MODELS) or not counts:
        raise ValueError("Unexpected frozen comparison")
    weights = [Fraction(1, len(counts) * counts[r["study_id"]]) for r in obs.values()]
    intervals = [_interval(row) for row in obs.values()]
    columns = [[model[k] for k in obs] for model in predictions.values()]
    relaxed, fixed = _convex_bounds(columns, intervals, weights)
    by_model = {}
    for name, column in zip(MODELS, columns, strict=True):
        raw = sum(w * _loss(p, y) for p, y, w in zip(column, intervals, weights, strict=True))
        expected = report[name]
        if (
            expected["evaluation_rows"] != len(obs)
            or expected["independent_groups"] != len(set(groups.values()))
            or not math.isclose(
                raw, expected["study_macro_interval_mae_pp"], rel_tol=0, abs_tol=1e-10
            )
        ):
            raise ValueError("Frozen metric mismatch")
        by_model[name] = {
            "frozen_mae_pp": float(raw),
            "monotone_min_pp": float(_monotone_min(column, intervals, weights)),
        }
    return {
        "sha256": hashes,
        "observations": len(obs),
        "studies": len(counts),
        "strict_groups": len(set(groups.values())),
        "models": len(columns),
        "predictions_checked": len(columns) * len(obs),
        "uses_heldout_labels": True,
        "diagnostic_only": True,
        "metric": "study_macro_interval_mae_pp",
        "per_observation_convex_floor_pp": float(relaxed),
        "global_convex_min_pp": float(fixed),
        "best_monotone_min_pp": min(r["monotone_min_pp"] for r in by_model.values()),
        "by_model": by_model,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--outputs", type=Path, default=Path("outputs"))
    print(json.dumps(run_audit(parser.parse_args().outputs), indent=2, allow_nan=False))
