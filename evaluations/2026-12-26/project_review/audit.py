"""Read existing evaluation tables, print aggregate diagnostics, and leave inputs intact."""

import csv
import json
from collections import defaultdict
from math import isclose
from pathlib import Path
from statistics import mean

EVAL = Path(__file__).resolve().parents[2]
OLD = EVAL / "2026-12-16/single_substitution"
EXT = EVAL / "2026-12-25/alkali_external"
RANK = EVAL / "2026-12-25/alkali_weighting"
PANEL = EVAL / "2026-12-26/alkali_dynamic"
LOCAL = EVAL.parent / "outputs/alkali-mac-training"


def read(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def group(rows, field):
    groups = defaultdict(list)
    for row in rows:
        groups[row[field]].append(row)
    return groups


def comparison_key(row):
    return row["obs_a"], row["obs_b"]


def minimum_gaps(old, external):
    # Only summary statistics leave the local snapshot. A point is a zero-width interval.
    views = LOCAL / "views/observations.csv"
    catalog = LOCAL / "optimization-v2/reference-catalog/public_residual_reference.csv"
    if not (views.exists() and catalog.exists()):
        return {}
    labels = {r["observation_id"]: r for r in read(views)}
    labels.update({r["record_id"]: r for r in read(catalog) if "huang2019-pcl-" in r["record_id"]})
    for row in read(EXT / "fig4c.csv"):
        ph = row.pop("ph")
        for name, value in row.items():
            # Same graph-reading convention as alkali_external/evaluate.py.
            labels[f"3JUG_{name}_{ph}"] = {
                "label_kind": "interval",
                "lower": max(0, float(value) - 2),
                "upper": float(value) + 2,
            }

    def bounds(record):
        r = labels[record]
        if r["label_kind"] == "point":
            return (float(r["value"]),) * 2
        assert r["label_kind"] == "interval"
        return float(r["lower"]), float(r["upper"])

    gaps = {}
    for row in old + external:
        key = comparison_key(row)
        (a, b), (c, d) = map(bounds, key)
        assert a <= b and c <= d
        assert int(row["direction"]) == (a > d) - (c > b)
        gaps[key] = max(0.0, a - d, c - b)
        if "min_gap_pp" in row:
            assert isclose(gaps[key], float(row["min_gap_pp"]), abs_tol=1e-8)
    return gaps


def ranking():
    old = read(OLD / "single.csv")
    skipped = [r for r in read(OLD / "excluded.csv") if r["differences"] == "1"]
    external = [r for r in read(EXT / "comparisons.csv") if r["run"] == "main"]
    gaps = minimum_gaps(old, external)
    # The old file orders A/B by observation ID. The external file uses construct ID.
    # Give each pair one canonical orientation before comparing different conditions.
    truth = {}
    for r in old + external:
        if not int(r["direction"]):
            continue
        left, right = (
            (r["construct_a"], r["construct_b"]) if "construct_a" in r else (r["pair"].split("|"))
        )
        key = comparison_key(r)
        assert key not in truth and left != right
        truth[key] = (
            "|".join(sorted([left, right])),
            1 if left < right else -1,
            int(r["direction"]),
        )
    folds = group(read(RANK / "folds.csv"), "mode")
    primary = folds["paper"]
    papers, pairs = group(primary, "paper"), group(primary, "pair")
    result = {
        "eligible": len(old) + len(skipped) + len(external),
        "decidable": len(primary),
        "papers": len(papers),
        "pairs": len(pairs),
        "sites": len(group(primary, "site")),
        "multi_temperature_papers": sum(len(group(g, "temperature")) > 1 for g in papers.values()),
        "multi_temperature_pairs": sum(len(group(g, "temperature")) > 1 for g in pairs.values()),
    }
    for mode in ("paper", "family", "cluster"):
        rows = folds[mode]
        assert len(rows) == len(truth) and {(r["a"], r["b"]) for r in rows} == truth.keys()
        for r in rows:
            key = r["a"], r["b"]
            pair, orientation, observed = truth[key]
            assert r["pair"] == pair and int(r["truth"]) == observed
            r["observed"] = orientation * observed
            r["predicted"] = r["observed"] * (2 * float(r["temp"]) - 1)
            if gaps:
                r["gap"] = gaps[key]
        studies = list(group(rows, "paper").values())
        scores = {"holdout_groups": len(group(rows, "omitted"))}
        for model in ("M2", "kernel", "ESM", "temp", "dynamic"):
            accuracy = mean(
                mean(mean(float(r[model]) for r in g) for g in group(s, "pair").values())
                for s in studies
            )
            scores[model] = {"paper_pct": round(100 * accuracy, 4)}
            if gaps:
                # Compare all decidable observations within a paper, then weight papers equally.
                losses = [sum(r["gap"] * (1 - float(r[model])) for r in s) for s in studies]
                scores[model]["mean_min_loss_pp"] = round(
                    mean(loss / len(s) for loss, s in zip(losses, studies, strict=True)), 4
                )
                scores[model]["min_gap_weighted_pct"] = round(
                    100
                    * (
                        1
                        - mean(
                            loss / sum(r["gap"] for r in s)
                            for loss, s in zip(losses, studies, strict=True)
                        )
                    ),
                    4,
                )
        scores["temp_vs_ESM_different"] = sum(r["temp"] != r["ESM"] for r in rows)
        result[mode] = scores
    varying = [g for g in pairs.values() if len(group(g, "ph")) > 1]
    switches = [g for g in varying if len(group(g, "observed")) > 1]
    result["multi_ph"] = {
        "pairs": len(varying),
        "papers": len({g[0]["paper"] for g in varying}),
        "observed_switches_by_paper": {
            p: sum(g[0]["paper"] == p for g in switches) for p in sorted(papers)
        },
        "temp_predicted_switches": sum({r["predicted"] for r in g} == {-1, 1} for g in varying),
    }
    return result


def sampling():
    draws = read(PANEL / "draws.csv")
    scopes = group(draws, "scope")
    closed = scopes["panel"]
    complete = [
        r for r in scopes["open"] if all(r[f"{m}_pct"] for m in ("standard", "static", "dynamic"))
    ]
    result = {
        "panel_draws": len(closed),
        "panel_changes": sum(r["standard"] != r["dynamic"] for r in closed),
        "open_draws": len(scopes["open"]),
        "open_measured": len(complete),
        "static_vs_dynamic_changes": sum(r["static"] != r["dynamic"] for r in draws),
        "panel_activity_pct": {
            m: round(
                mean(
                    mean(float(r[m + "_pct"]) for r in g) for g in group(closed, "protein").values()
                ),
                5,
            )
            for m in ("standard", "static", "dynamic")
        },
    }
    for mode, rows in group(read(PANEL / "conditions.csv"), "mode").items():
        deltas = {
            p: mean(float(r["dynamic"]) - float(r["standard"]) for r in g)
            for p, g in group(rows, "protein").items()
        }
        # Delete one protein from the published predictions, without refitting.
        result[mode] = {
            "mean_pp": round(mean(deltas.values()), 5),
            "mean_without_protein_pp": {
                p: round(mean(d for name, d in deltas.items() if name != p), 5) for p in deltas
            },
        }
    return result


if __name__ == "__main__":
    report = {"ranking": ranking()}
    if (PANEL / "draws.csv").exists():
        report["sampling"] = sampling()
    print(json.dumps(report, indent=2, sort_keys=True))
