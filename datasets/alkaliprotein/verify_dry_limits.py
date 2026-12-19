"""Independently check the 12 archived error limits using SciPy HiGHS linear programs."""

import argparse
import json
import math
import platform
from collections import Counter
from hashlib import sha256
from pathlib import Path

import numpy as np
import scipy
from dry_limits import _read
from scipy.optimize import linprog

DIRECTORY = Path("alkaliprotein/dry-program-2026-12-13")
TOLERANCE = 1e-9


def _interval(row):
    if row["label_kind"] == "point":
        return (float(row["value"]),) * 2
    if row["label_kind"] == "interval":
        return float(row["lower"]), float(row["upper"])
    if row["label_kind"] == "right_censored" and not row["upper"]:
        return float(row["lower"]), math.inf
    raise ValueError("Unknown label type")


def _solve(matrix, intervals, scale, *, ordering=None, ranges=None):
    # Prediction coordinates followed by nonnegative interval-distance slack.
    n, k = matrix.shape
    lhs = np.vstack((np.c_[matrix, -np.eye(n)], np.c_[-matrix, -np.eye(n)]))
    rhs = np.r_[intervals[:, 1], -intervals[:, 0]]
    mask = np.isfinite(rhs)
    lhs, rhs = lhs[mask], rhs[mask]
    options = {}
    if ordering is not None:
        # Use exact decimal comparisons for the order. Enforce both inequalities for ties.
        order = sorted(range(n), key=ordering.__getitem__)
        extra = []
        for i, j in zip(order[:-1], order[1:], strict=True):
            row = np.zeros(k + n)
            row[i], row[j] = 1, -1
            extra.append(row)
            if ordering[i] == ordering[j]:
                extra.append(-row)
        lhs = np.vstack((lhs, extra))
        rhs = np.r_[rhs, np.zeros(len(extra))]
        options["bounds"] = [(None, None)] * k + [(0, None)] * n
    elif ranges is not None:
        options["bounds"] = ranges + [(0, None)] * n
    else:
        options["A_eq"] = np.r_[np.ones(k), np.zeros(n)][None, :]
        options["b_eq"] = [1]
    result = linprog(np.r_[np.zeros(k), scale], A_ub=lhs, b_ub=rhs, method="highs", **options)
    if not result.success or not math.isfinite(result.fun):
        raise ValueError(f"HiGHS verification failed with status {result.status}")
    return float(result.fun)


def verify(outputs: Path) -> dict:
    source = outputs / DIRECTORY / "limits.json"
    raw = source.read_bytes()
    archived = json.loads(raw)
    # Reuse only the hash-checked archive loader. No original bound routines are called.
    obs, groups, rounds, official, transfer, hashes = _read(outputs)
    studies = Counter(r["study_id"] for r in obs.values())
    if (
        archived["sha256"] != hashes
        or archived["metric"] != "study_macro_interval_mae_pp"
        or archived["studies"] != len(studies)
        or archived["observations"] != len(obs)
        or archived["strict_groups"] != len(set(groups.values()))
    ):
        raise ValueError("Inconsistent reference archive")
    scale = np.array([1 / (len(studies) * studies[r["study_id"]]) for r in obs.values()])
    intervals = np.array([_interval(r) for r in obs.values()])
    nested = {"nested_selection": transfer.pop("nested_selection")}
    stages = {
        "original": rounds,
        "with_matched_ephod": official,
        "with_transfer": transfer,
        "with_nested_selection": nested,
    }
    if archived["stages"].keys() != stages.keys():
        raise ValueError("Unexpected reference stages")
    monotone, checks = {}, []
    total = 0
    identity = np.eye(len(obs))
    for stage, additional in stages.items():
        reference = archived["stages"][stage]
        total += len(additional)
        for predictions in additional.values():
            column = tuple(predictions[k] for k in obs)
            if column not in monotone:
                monotone[column] = _solve(identity, intervals, scale, ordering=column)
        if reference["nominal_columns"] != total or reference["exact_unique_columns"] != len(
            monotone
        ):
            raise ValueError("Inconsistent prediction coverage")
        matrix = np.array(list(monotone), dtype=float).T
        values = {
            "global_convex_min_pp": _solve(matrix, intervals, scale),
            "per_observation_convex_floor_pp": _solve(
                identity, intervals, scale, ranges=[(min(v), max(v)) for v in matrix]
            ),
            "best_monotone_min_pp": min(monotone.values()),
        }
        for metric, lp in values.items():
            previous = reference[metric]
            if not math.isfinite(previous):
                raise ValueError("Invalid reference metric")
            checks.append(
                {
                    "stage": stage,
                    "metric": metric,
                    "archived_pp": previous,
                    "lp_pp": lp,
                    "absolute_difference_pp": abs(lp - previous),
                }
            )
    largest = max(r["absolute_difference_pp"] for r in checks)
    return {
        "verifier_version": 1,
        "solver": "scipy.optimize.linprog(method=highs)",
        "versions": {
            "python": platform.python_version(),
            "numpy": np.__version__,
            "scipy": scipy.__version__,
        },
        "reference_sha256": sha256(raw).hexdigest(),
        "verifier_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
        "checks": checks,
        "comparisons": len(checks),
        "linear_programs": len(monotone) + 2 * len(stages),
        "max_abs_diff_pp": largest,
        "tolerance_pp": TOLERANCE,
        "passed": largest <= TOLERANCE,
        "scope": "Independent numerical verification on the same authenticated archive inputs. "
        "Only aggregate retrospective error limits are reported.",
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--outputs", type=Path, default=Path("outputs"))
    outputs = parser.parse_args().outputs
    ledger = verify(outputs)
    destination = outputs / DIRECTORY / "limits_check.json"
    destination.write_text(json.dumps(ledger, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(json.dumps({k: v for k, v in ledger.items() if k != "checks"}, allow_nan=False))
    if not ledger["passed"]:
        raise SystemExit(1)
