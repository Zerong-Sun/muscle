"""Measure training-fold hidden midpoint interpolation on frozen enzyme holdouts."""

import argparse
import csv
import json
from collections import Counter, defaultdict
from itertools import combinations
from pathlib import Path

import numpy as np
from build_report_views import digest
from mac_training_baselines import (
    by_group,
    conditions,
    fit,
    fold_transform,
    group_weights,
    label_interval,
    load_embeddings,
    metrics,
    paired_mae,
    pool,
    read_table,
)
from verify_dataset import require

TASK = "enzyme_residual_activity_after_alkali"
MODEL = "M3_35M"
MASS = 0.10
KEYS = (
    "study_id",
    "family_id",
    "parent_id",
    "task_id",
    "unit",
    "denominator",
    "exposure_id",
    "readout_id",
)
CONTROL = "frozen_no_augmentation"
SHAM = "endpoint_reweight_only"
MIDPOINT = "hidden_midpoint"
PAIR_COLUMNS = (
    "fold_id",
    "observation_a",
    "observation_b",
    "study_id",
    "denominator",
    "exposure_id",
    "readout_id",
    "synthetic_fit_weight",
)


def frozen_inputs(root):
    views = root / "views"
    manifest = json.loads((views / "views_manifest.json").read_text(encoding="utf-8"))
    eligible = {
        row["observation_id"]: row
        for row in read_table(views, "observations.csv", manifest)
        if row["model_eligible"] == "true" and row["domain"] == "enzyme" and row["task_id"] == TASK
    }
    require(
        eligible and {row["unit"] for row in eligible.values()} == {"percent"}, "Invalid task units"
    )
    constructs = {row["construct_id"] for row in eligible.values()}
    vectors, provenance = load_embeddings([f"{MODEL}={root / 'embeddings/esm2_35m.npz'}"])
    cache = {
        row["construct_id"]: pool(
            row["construct_id"], json.loads(row["chains_json"]), vectors, MODEL
        )
        for row in read_table(views, "constructs.csv", manifest)
        if row["construct_id"] in constructs
    }
    require(
        cache.keys() == constructs and all(value is not None for value in cache.values()),
        "Missing verified embeddings",
    )
    folds = defaultdict(list)
    for row in read_table(views, "split_manifest.csv", manifest):
        if (
            (row["protocol"], row["identity_threshold_pct"], row["scorable"])
            == ("joint_strict", "40", "true")
            and row["observation_id"] in eligible
            and row["assignment"] in {"train", "test"}
        ):
            require(row["partition"] == "development", "Interpolation is restricted to development")
            folds[row["fold_id"]].append(row)
    return eligible, {key: values[0] for key, values in cache.items()}, folds, provenance[MODEL][0]


def eligible_pairs(rows, vectors, bounds, condition_values):
    groups = defaultdict(list)
    for index, row in enumerate(rows):
        key = tuple(row[field] for field in KEYS)
        if all(key) and np.isfinite(bounds[index]).all():
            groups[key].append(index)
    for items in groups.values():
        for i, j in combinations(items, 2):
            if rows[i]["construct_id"] == rows[j]["construct_id"] or np.array_equal(
                vectors[i], vectors[j]
            ):
                continue
            left, right = condition_values[i], condition_values[j]
            require(
                left[1] == right[1] and np.array_equal(left[0], right[0], equal_nan=True),
                "Equal exposure/readout keys disagree in model condition values",
            )
            yield i, j


def model_variants(train, held, cache):
    train_conds, held_conds = [[conditions(row) for row in rows] for rows in (train, held)]
    train_num, train_cat = zip(*train_conds, strict=True)
    held_num, held_cat = zip(*held_conds, strict=True)
    xcond, hcond = fold_transform(np.array(train_num), np.array(held_num), train_cat, held_cat)
    xv, hv = [np.array([cache[row["construct_id"]] for row in rows]) for rows in (train, held)]
    xseq, hseq = fold_transform(xv, hv)
    design, scoring = np.column_stack((xcond, xseq)), np.column_stack((hcond, hseq))
    bounds = np.array([label_interval(row) for row in train])
    original = group_weights(train)
    pairs = list(eligible_pairs(train, xv, bounds, train_conds))
    fit_control = fit(design, scoring, bounds, original, "percent")
    if not pairs:
        return {CONTROL: fit_control, SHAM: fit_control, MIDPOINT: fit_control}, pairs, np.empty(0)

    study = np.array([row["study_id"] for row in train])
    first, second = np.array(pairs).T
    counts = Counter(study[first])
    budget = {key: MASS * original[study == key].sum() for key in counts}
    synthetic_weights = np.array([budget[key] / counts[key] for key in study[first]])
    rescaled = original * np.where(np.isin(study, list(counts)), 1 - MASS, 1.0)
    reweight = rescaled.copy()
    np.add.at(reweight, first, synthetic_weights / 2)
    np.add.at(reweight, second, synthetic_weights / 2)
    require(
        np.allclose(
            [original[study == key].sum() for key in set(study)],
            [reweight[study == key].sum() for key in set(study)],
        ),
        "Interpolation changed the study mass",
    )
    interpolated = np.column_stack((xcond[first], (xseq[first] + xseq[second]) / 2))
    out = {
        CONTROL: fit_control,
        SHAM: fit(design, scoring, bounds, reweight, "percent"),
        MIDPOINT: fit(
            np.vstack((design, interpolated)),
            scoring,
            np.vstack((bounds, (bounds[first] + bounds[second]) / 2)),
            np.concatenate((rescaled, synthetic_weights)),
            "percent",
        ),
    }
    return out, pairs, synthetic_weights


def reference_predictions(root):
    baseline = root / "baselines/development_predictions.csv"
    prior = json.loads(baseline.with_name("development_metrics.json").read_text(encoding="utf-8"))
    require(digest(baseline) == prior["prediction_table_sha256"], "Baseline predictions changed")
    require(
        digest(root / "views/views_manifest.json") == prior["views_manifest_sha256"],
        "Baseline fold file changed",
    )
    with baseline.open(encoding="utf-8", newline="") as stream:
        return {
            (r["fold_id"], r["observation_id"]): float(r["prediction"])
            for r in csv.DictReader(stream)
            if (r["protocol"], r["task_id"], r["cohort"], r["model"])
            == ("joint_strict", TASK, "matched_esm2", MODEL)
        }, digest(baseline)


def write_csv(path, rows, columns=None):
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=columns or list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def run(root, output):
    eligible, cache, folds, embedding = frozen_inputs(root)
    reference, reference_hash = reference_predictions(root)
    predictions, occurrences, support, shown = defaultdict(list), [], [], {}
    for fold, members in sorted(folds.items()):
        selected = {
            side: [m for m in members if m["assignment"] == side] for side in ("train", "test")
        }
        if not selected["test"]:
            continue
        for key in ("construct_id", "observation_id", "group_id"):
            require(
                not {r[key] for r in selected["train"]} & {r[key] for r in selected["test"]},
                f"{fold} has overlap in {key}",
            )
        train, held = (
            [eligible[m["observation_id"]] for m in selected[side]] for side in ("train", "test")
        )
        results, pairs, weights = model_variants(train, held, cache)
        for i, j in pairs:
            require(
                train[i]["denominator"] == train[j]["denominator"], "The pair denominator changed"
            )
        support.append(
            dict(
                fold_id=fold,
                training_rows=len(train),
                held_rows=len(held),
                pairs=len(pairs),
                source_studies=len({train[i]["study_id"] for i, _ in pairs}),
                synthetic_weight=float(weights.sum()),
            )
        )
        for (i, j), weight in zip(pairs, weights, strict=True):
            left, right = train[i], train[j]
            occurrences.append(
                dict(
                    fold_id=fold,
                    observation_a=left["observation_id"],
                    observation_b=right["observation_id"],
                    study_id=left["study_id"],
                    denominator=left["denominator"],
                    exposure_id=left["exposure_id"],
                    readout_id=left["readout_id"],
                    synthetic_fit_weight=float(weight),
                )
            )
        for arm, values in results.items():
            for r, member, score in zip(held, selected["test"], values, strict=True):
                low, high = label_interval(r)
                key = (fold, r["observation_id"])
                if arm == CONTROL:
                    shown[key] = float(score)
                predictions[arm].append(
                    dict(
                        fold_id=fold,
                        group_id=member["group_id"],
                        model=arm,
                        observation_id=r["observation_id"],
                        study_id=r["study_id"],
                        family_id=r["family_id"],
                        construct_id=r["construct_id"],
                        label_kind=r["label_kind"],
                        denominator=r["denominator"],
                        lower=low if np.isfinite(low) else None,
                        upper=high if np.isfinite(high) else None,
                        prediction=float(score),
                    )
                )
    require(
        shown and shown.keys() == reference.keys(), "Baseline and augmentation held rows differ"
    )
    max_delta = max(abs(value - reference[key]) for key, value in shown.items())
    require(max_delta < 1e-8, "No-augmentation arm differs from the frozen baseline")
    output.mkdir(parents=True, exist_ok=True)
    prediction = output / "interpolation_held_predictions.csv"
    per_fold = output / "interpolation_fold_support.csv"
    pair_provenance = output / "interpolation_training_pair_provenance.csv"
    write_csv(prediction, [row for rows in predictions.values() for row in rows])
    write_csv(per_fold, support)
    write_csv(pair_provenance, occurrences, PAIR_COLUMNS)
    summary = {
        "view_sha256": digest(root / "views/views_manifest.json"),
        "original_baseline_prediction_sha256": reference_hash,
        "embedding": embedding,
        "task": TASK,
        "split": "joint_strict_40pct_retrospective_development",
        "comparison": "same held observations in all three arms",
        "same_exposure_readout_pair_keys": KEYS,
        "regression": "interval Huber ridge with preprocessing fit on original training rows",
        "interpolation": "midpoint of frozen vectors and finite bounds with fixed conditions",
        "sham": "return each midpoint weight in equal halves to its two original observations",
        "paired_study_mass": MASS,
        "real_held_rows": len(shown),
        "fold_support": support,
        "unique_train_pairs": len(
            {tuple(sorted((r["observation_a"], r["observation_b"]))) for r in occurrences}
        ),
        "pair_fold_occurrences": len(occurrences),
        "promoted_biological_observations": 0,
        "maximum_baseline_replay_error_pp": max_delta,
        "held_predictions_sha256": digest(prediction),
        "fold_support_sha256": digest(per_fold),
        "training_pair_provenance_sha256": digest(pair_provenance),
        "models": {
            arm: {"pooled": metrics(rows), "by_study": by_group(rows, "study_id")["macro"]}
            for arm, rows in predictions.items()
        },
        "paired_group_mae_delta_pp": {
            f"{arm}_minus_{base}": paired_mae(predictions[arm], predictions[base])
            for arm, base in ((MIDPOINT, CONTROL), (MIDPOINT, SHAM), (SHAM, CONTROL))
        },
    }
    (output / "interpolation_metrics.json").write_text(
        json.dumps(summary, indent=2, allow_nan=False) + "\n", encoding="utf-8"
    )
    print(f"{len(shown)} real held observations and {len(occurrences)} training pair occurrences")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("training_root", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    run(args.training_root, args.output)
