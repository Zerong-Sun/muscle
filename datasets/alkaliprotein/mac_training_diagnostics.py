"""Check learning by independent group and the data support for later training phases."""

from __future__ import annotations

import argparse
import csv
import json
from collections import Counter, defaultdict
from itertools import combinations
from pathlib import Path

import numpy as np
from alkali_query_inputs import optional_bound
from build_report_views import digest
from mac_training_baselines import (
    conditions,
    fit,
    fold_transform,
    group_weights,
    label_interval,
    load_embeddings,
    pool,
    read_table,
)

ROOT = Path(__file__).resolve().parents[2]
WORK = ROOT / "outputs/alkali-mac-training"
RESIDUAL = "enzyme_residual_activity_after_alkali"
PANEL = "WO2018206302A1"
EXPOSURE = ("exposure_ph", "exposure_temperature_c", "exposure_duration_h")


def distances(train, held, cache):
    train_n, train_cat = zip(*(conditions(row) for row in train), strict=True)
    held_n, held_cat = zip(*(conditions(row) for row in held), strict=True)
    exposure = fold_transform(np.array(train_n), np.array(held_n), train_cat, held_cat)
    matrix = fold_transform(
        np.array([cache[row["construct_id"]][0] for row in train]),
        np.array([cache[row["construct_id"]][0] for row in held]),
    )
    design = tuple(np.column_stack(blocks) for blocks in zip(exposure, matrix, strict=True))
    bounds = np.array([label_interval(row) for row in train])
    lo, hi = np.array([label_interval(row) for row in held]).T
    weights = {
        "study_construct_balanced": group_weights(train),
        "row_balanced": np.full(len(train), 1 / len(train)),
    }
    for model, (x, z) in (("M1", exposure), ("M3", design)):
        for weighting, w in weights.items():
            y = fit(x, z, bounds, w, "percent")
            yield model, weighting, np.abs(y - np.clip(y, lo, hi))


def exposure_support(train, held):
    train_cases = []
    for row in train:
        if all(row[key] for key in EXPOSURE):
            train_cases.append(tuple(float(row[key]) for key in EXPOSURE))
    if not train_cases:
        return ["training_values_missing"] * len(held)
    low = np.min(train_cases, axis=0)
    high = np.max(train_cases, axis=0)
    exact = set(train_cases)
    support = []
    for row in held:
        if not all(row[key] for key in EXPOSURE):
            support.append("held_values_missing")
            continue
        values = tuple(float(row[key]) for key in EXPOSURE)
        state = "outside_marginal_range"
        if all(low <= values) and all(high >= values):
            state = "inside_marginal_range"
        support.append("exact_triplet" if values in exact else state)
    return support


def fallback_audit(baselines, view_hash):
    meta = json.loads((baselines / "development_metrics.json").read_text(encoding="utf-8"))
    path = baselines / "development_predictions.csv"
    if (
        meta["views_manifest_sha256"] != view_hash
        or digest(path) != meta["prediction_table_sha256"]
    ):
        raise ValueError("Baseline predictions differ from the frozen views or declared checksum")
    sides = defaultdict(dict)
    with path.open(encoding="utf-8", newline="") as file:
        for row in csv.DictReader(file):
            if row["protocol"] != "joint_strict" or row["task_id"] != RESIDUAL:
                continue
            sides[row["cohort"], row["model"]][row["fold_id"], row["observation_id"]] = row
    full = sides["matched_esm2", "M3"]
    if not full:
        raise ValueError("No full-cohort M3 predictions for the joint strict endpoint")
    scores = {}
    for model in ("M3", "M7", "M8"):
        covered = sides["matched_structure", model] if model != "M3" else {}
        if covered.keys() - full.keys():
            raise ValueError("Unexpected structure prediction outside the sequence cohort")
        errors = defaultdict(list)
        for key, base in full.items():
            row = covered.get(key, base)
            prediction = float(row["prediction"])
            lower = optional_bound(row["lower"], -np.inf)
            upper = optional_bound(row["upper"], np.inf)
            errors[row["study_id"]].append(abs(prediction - min(max(prediction, lower), upper)))
        scores[model] = {
            "structure_rows": len(covered),
            "sequence_fallback_rows": len(full) - len(covered),
            "research_macro_interval_mae_pp": float(np.mean([np.mean(v) for v in errors.values()])),
            "pooled_interval_mae_pp": float(
                np.mean([v for group in errors.values() for v in group])
            ),
        }
    return scores


def run(views, output, embedding, baselines):
    manifest = json.loads((views / "views_manifest.json").read_text())
    rows = read_table(views, "observations.csv", manifest)
    eligible = {row["observation_id"]: row for row in rows if row["model_eligible"] == "true"}
    primary = {oid: r for oid, r in eligible.items() if r["task_id"] == RESIDUAL}
    construct_ids = {row["construct_id"] for row in primary.values()}
    chains = {
        row["construct_id"]: json.loads(row["chains_json"])
        for row in read_table(views, "constructs.csv", manifest)
        if row["construct_id"] in construct_ids
    }
    raw, _ = load_embeddings([f"M3={embedding}"])
    embeddings = {key: pool(key, value, raw, "M3") for key, value in chains.items()}
    if any(value is None for value in embeddings.values()):
        raise ValueError("The primary endpoint requires complete M3 cache coverage")

    folds = defaultdict(list)
    for member in read_table(views, "split_manifest.csv", manifest):
        if (
            member["protocol"] == "joint_strict"
            and member["identity_threshold_pct"] == "40"
            and member["observation_id"] in primary
            and member["scorable"] == "true"
        ):
            folds[member["fold_id"]].append(member)
    results = []
    exposure_counts = Counter()
    for fold, members in sorted(folds.items()):
        held = []
        train = defaultdict(list)
        for member in members:
            row = primary[member["observation_id"]]
            if member["assignment"] == "train":
                train[member["group_id"]].append(row)
            elif member["assignment"] == "test":
                held.append(row)
        if len(train) < 2 or not held:
            continue
        exposure_counts.update(
            exposure_support([r for group in train.values() for r in group], held)
        )
        for count in range(2, len(train) + 1):
            errors = defaultdict(list)
            used = 0
            for group_ids in combinations(sorted(train), count):
                sample = [row for key in group_ids for row in train[key]]
                if len({row["study_id"] for row in sample}) < 2:
                    continue
                used += 1
                for model, weighting, delta in distances(sample, held, embeddings):
                    errors[model, weighting].append(float(delta.mean()))
            for (model, weighting), values in sorted(errors.items()):
                results.append(
                    {
                        "fold_id": fold,
                        "training_groups": count,
                        "subsets": used,
                        "held_observations": len(held),
                        "model": model,
                        "weighting": weighting,
                        "mean_held_mae_interval_pp": float(np.mean(values)),
                    }
                )
    if not results:
        raise ValueError("No scorable 40% joint strict primary-endpoint folds")
    output.mkdir(parents=True, exist_ok=True)
    with (output / "learning_curve_by_fold.csv").open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(results[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(results)
    endpoint_tasks = defaultdict(set)
    domains = defaultdict(set)
    for row in eligible.values():
        key = (row["construct_id"], row["exposure_id"])
        endpoint_tasks[key].add(row["task_id"])
        domains[key].add(row["domain"])
    panel = [row for row in rows if row["study_id"] == PANEL]
    status = {
        "views_manifest_sha256": digest(views / "views_manifest.json"),
        "cache_sha256": digest(embedding),
        "primary_protocol": "joint_strict_40pct_retrospective",
        "held_conditions_vs_full_training": dict(exposure_counts),
        "learning_curve_rows": len(results),
        "training_group_sizes": sorted({row["training_groups"] for row in results}),
        "learning_curve_validation_folds": len({row["fold_id"] for row in results}),
        "learning_curve_note": "Compare group sizes within the same retrospective fold.",
        "same_construct_exposure_with_multiple_tasks": sum(
            len(tasks) > 1 for tasks in endpoint_tasks.values()
        ),
        "same_construct_exposure_with_multiple_domains": sum(
            len(values) > 1 for values in domains.values()
        ),
        "mannanase_panel_rows": len(panel),
        "mannanase_panel_rows_model_eligible": sum(
            row["model_eligible"] == "true" for row in panel
        ),
        "locked_prospective_observations": sum(
            member["protocol"] == "snapshot_partition" and member["partition"] != "development"
            for member in read_table(views, "split_manifest.csv", manifest)
        ),
        "full_cohort_structure_fallback": fallback_audit(
            baselines, digest(views / "views_manifest.json")
        ),
    }
    (output / "phase_gates.json").write_text(json.dumps(status, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(status))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--views", type=Path, default=WORK / "views")
    parser.add_argument("--output", type=Path, default=WORK / "diagnostics")
    parser.add_argument("--embedding", type=Path, default=WORK / "embeddings/esm2_150m.npz")
    parser.add_argument("--baselines", type=Path, default=WORK / "baselines")
    options = parser.parse_args()
    run(options.views, options.output, options.embedding, options.baselines)
