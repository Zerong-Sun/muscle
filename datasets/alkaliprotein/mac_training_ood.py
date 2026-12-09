"""Measure retrospective error by fold-specific condition and sequence support."""

from __future__ import annotations

import argparse
import csv
import json
import math
from collections import Counter, defaultdict
from pathlib import Path
from statistics import fmean

import numpy as np
from alkali_query_inputs import optional_bound
from build_report_views import digest
from mac_training_baselines import read_table
from mac_training_diagnostics import EXPOSURE, RESIDUAL, exposure_support, fallback_audit
from mac_training_external import nearest_chain
from verify_dataset import require

WORK = Path(__file__).resolve().parents[2] / "outputs/alkali-mac-training"
PROTOCOL = "joint_strict"
BASELINE_MODELS = ("M1", "M3", "M3_35M")
EPHOD_MODELS = ("M4", "M6")
MIN_BOOTSTRAP_GROUPS = 5


def read_predictions(folder, cohort, models, views_digest):
    spec = json.loads((folder / "development_metrics.json").read_text(encoding="utf-8"))
    path = folder / "development_predictions.csv"
    require(
        spec["views_manifest_sha256"] == views_digest
        and spec["identity_threshold_pct"] == 40
        and spec["prediction_table_sha256"] == digest(path),
        "Prediction provenance differs",
    )
    values = {model: {} for model in models}
    with path.open(encoding="utf-8", newline="") as f:
        for row in csv.DictReader(f):
            model = row["model"]
            if (
                model in values
                and row["cohort"] == cohort
                and row["protocol"] == PROTOCOL
                and row["task_id"] == RESIDUAL
                and row["unit"] == "percent"
            ):
                index = (row["fold_id"], row["observation_id"])
                require(index not in values[model], f"Duplicate prediction {model}/{index}")
                values[model][index] = row
    return values, spec["prediction_table_sha256"]


def status_for_folds(observations, constructs, memberships):
    folds = defaultdict(lambda: {"train": [], "test": []})
    for row in memberships:
        if (
            row["protocol"] == PROTOCOL
            and row["identity_threshold_pct"] == "40"
            and row["scorable"] == "true"
            and row["observation_id"] in observations
            and row["assignment"] in {"train", "test"}
        ):
            require(row["partition"] == "development", "Expected retrospective development rows")
            folds[row["fold_id"]][row["assignment"]].append(row)
    matches = []
    for foldid, split in sorted(folds.items()):
        train, held = [
            [observations[r["observation_id"]] for r in split[key]] for key in ("train", "test")
        ]
        if not held:
            continue
        require(train, f"No primary-endpoint training observations in {foldid}")
        require(
            not {r["construct_id"] for r in train} & {r["construct_id"] for r in held},
            f"Construct overlap in {foldid}",
        )
        require(
            not {r["group_id"] for r in split["train"]} & {r["group_id"] for r in split["test"]},
            f"Strict group overlap in {foldid}",
        )
        references = {
            chain["sequence_sha256"]: chain["sequence"]
            for r in train
            for chain in constructs[r["construct_id"]]
        }
        aligned = {}
        condition_flags = exposure_support(train, held)
        for row, membership, condition in zip(held, split["test"], condition_flags, strict=True):
            (chain,) = constructs[row["construct_id"]]
            fingerprint = chain["sequence_sha256"]
            if fingerprint not in aligned:
                require(fingerprint not in references, f"Exact sequence crosses {foldid}")
                aligned[fingerprint] = nearest_chain(chain["sequence"], references.items())
            best = aligned[fingerprint]
            identity = best["identity"] if best else None
            seq_group = (
                "no_pair_meets_coverage"
                if identity is None
                else "identity_lt_30pct"
                if identity < 0.30
                else "identity_30_to_lt40pct"
                if identity < 0.40
                else "identity_ge_40pct"
            )
            matches.append(
                {
                    "fold_id": foldid,
                    "observation_id": row["observation_id"],
                    "group_id": membership["group_id"],
                    "study_id": row["study_id"],
                    "construct_id": row["construct_id"],
                    "family_id": row["family_id"],
                    "exposure_support": condition,
                    "sequence_support": seq_group,
                    "closest_training_sequence_sha256": best["training_chain_sha256"]
                    if best
                    else "",
                    "closest_training_sequence_identity": identity,
                    "closest_query_coverage": best["query_coverage"] if best else None,
                    "closest_train_coverage": best["training_coverage"] if best else None,
                    "fold_training_rows": len(train),
                    "fold_training_unique_chains": len(references),
                }
            )
    require(
        len(matches) == len(observations) == len({r["observation_id"] for r in matches}),
        "Expected exactly one strict validation assignment per eligible observation",
    )
    return matches


def interval_distance(row):
    low = optional_bound(row["lower"], -math.inf)
    high = optional_bound(row["upper"], math.inf)
    prediction = float(row["prediction"])
    require(low <= high and math.isfinite(prediction), "Invalid held prediction or label bounds")
    return abs(prediction - min(max(prediction, low), high))


def grouped_metrics(rows, predictions):
    groups = defaultdict(list)
    for row in rows:
        groups[row["group_id"]].append(row)
    models = {}
    for model, values in predictions.items():
        by_group = []
        by_study = defaultdict(list)
        individual = []
        for _, subset in sorted(groups.items()):
            pairs = []
            for row in subset:
                key = (row["fold_id"], row["observation_id"])
                val, control = values[key], predictions["M1"][key]
                require(
                    all(val[field] == control[field] for field in ("lower", "upper", "group_id")),
                    f"Incompatible reference prediction for {key}",
                )
                error, ref_error = interval_distance(val), interval_distance(control)
                individual.append(error)
                by_study[row["study_id"]].append(error)
                pairs.append((error, error - ref_error))
            by_group.append(tuple(map(fmean, zip(*pairs, strict=True))))
        error, delta = np.asarray(by_group).T
        interval = None
        if len(delta) >= MIN_BOOTSTRAP_GROUPS and model != "M1":
            rng = np.random.default_rng(20261207)
            interval = np.quantile(
                rng.choice(delta, size=(2000, len(delta))).mean(axis=1), [0.025, 0.975]
            ).tolist()
        models[model] = {
            "pooled_interval_mae_pp": fmean(individual),
            "research_macro_interval_mae_pp": fmean(map(fmean, by_study.values())),
            "group_macro_interval_mae_pp": float(error.mean()),
            "paired_group_macro_difference_vs_m1_pp": float(delta.mean()),
            "paired_group_bootstrap_95pct_pp": interval,
        }
    obs = [predictions["M1"][(row["fold_id"], row["observation_id"])] for row in rows]
    widths = [
        float(r["upper"]) - float(r["lower"])
        for r in obs
        if r["label_kind"] == "interval" and r["lower"] and r["upper"]
    ]
    return {
        "observations": len(rows),
        "groups": len(groups),
        "research_studies": len({r["study_id"] for r in rows}),
        "label_kind_counts": dict(Counter(row["label_kind"] for row in obs)),
        "finite_intervals_median_width_pp": float(np.median(widths)) if widths else None,
        "models": models,
    }


def run(views, baseline, ephod, output, structure_benchmarks=()):
    manifest_path = views / "views_manifest.json"
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    observations = {
        row["observation_id"]: row
        for row in read_table(views, "observations.csv", manifest)
        if row["model_eligible"] == "true" and row["task_id"] == RESIDUAL
    }
    constructs = {
        row["construct_id"]: json.loads(row["chains_json"])
        for row in read_table(views, "constructs.csv", manifest)
    }
    memberships = read_table(views, "split_manifest.csv", manifest)
    rows = status_for_folds(observations, constructs, memberships)
    view_hash = digest(manifest_path)
    m, base_hash = read_predictions(baseline, "matched_esm2", BASELINE_MODELS, view_hash)
    e, ephod_hash = read_predictions(ephod, "matched_ephod", EPHOD_MODELS, view_hash)
    predictions = m | e
    expected = {(row["fold_id"], row["observation_id"]) for row in rows}
    require(
        all(set(entries) == expected for entries in predictions.values()),
        "Matched cohorts must cover the same validation observations",
    )
    for row in rows:
        index = (row["fold_id"], row["observation_id"])
        require(
            all(entries[index]["group_id"] == row["group_id"] for entries in predictions.values()),
            f"Unexpected held group for {index}",
        )
    status = {
        "views_manifest_sha256": view_hash,
        "prediction_table_sha256": {"baselines": base_hash, "ephod": ephod_hash},
        "evaluation_scope": "retrospective joint strict 40% only",
        "condition_support_fields": EXPOSURE,
        "sequence_support": "global BLOSUM62, 80% bidirectional coverage",
        "minimum_groups_for_paired_interval": MIN_BOOTSTRAP_GROUPS,
        "overall": grouped_metrics(rows, predictions),
    }
    for key in ("exposure_support", "sequence_support"):
        groups = defaultdict(list)
        for row in rows:
            groups[row[key]].append(row)
        status[key] = {
            group: grouped_metrics(entries, predictions)
            for group, entries in sorted(groups.items())
        }
    status["structure_fallback_on_full_cohort"] = {
        f"{folder.parent.name}/{folder.name}": fallback_audit(folder, view_hash)
        for folder in structure_benchmarks
    }
    output.mkdir(parents=True, exist_ok=True)
    with (output / "support_by_observation.csv").open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    (output / "ood_retrospective.json").write_text(
        json.dumps(status, indent=2, allow_nan=False) + "\n", encoding="utf-8"
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--views", type=Path, default=WORK / "views")
    parser.add_argument("--baseline", type=Path, default=WORK / "baselines")
    parser.add_argument("--ephod", type=Path, default=WORK / "ephod/matched-baselines")
    parser.add_argument("--output", type=Path, default=WORK / "diagnostics/ood")
    parser.add_argument("--structure-benchmark", type=Path, action="append", default=[])
    args = parser.parse_args()
    run(args.views, args.baseline, args.ephod, args.output, args.structure_benchmark)
