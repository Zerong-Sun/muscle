"""Compare fold-safe condition and frozen-sequence baselines for three benign enzyme studies."""

import argparse
from collections import defaultdict
import csv
import json
from pathlib import Path

import numpy as np

from build_report_views import digest
from verify_dataset import require, verify

STUDIES = {"10.1186/s12896-016-0310-9", "10.1007/s00253-023-12868-8", "10.1038/s41598-024-57819-z"}
TASK = "enzyme_residual_activity_after_alkali"
CHECKPOINT = "6fbf070e65b0b7291e7bbcd451118c216cff79d8"


def interval(row):
    kind = row["label_kind"]
    if kind == "point":
        return float(row["value"]), float(row["value"])
    if kind == "interval":
        return float(row["lower"]), float(row["upper"])
    raise ValueError(f"Unexpected label type: {kind}")


def normalize(train, test):
    center = train.mean(axis=0)
    spread = train.std(axis=0)
    spread[spread < 1e-8] = 1
    scale = spread * np.sqrt(max(1, train.shape[1]))
    return (train - center) / scale, (test - center) / scale


def fit(train, bounds, weights, test):
    # Distance to a measured interval is zero inside that interval.
    x = np.column_stack((np.ones(len(train)), train))
    z = np.column_stack((np.ones(len(test)), test))
    coef = np.zeros(x.shape[1])
    coef[0] = np.average(bounds.mean(axis=1), weights=weights)
    step = 1 / (np.linalg.norm(x * np.sqrt(weights[:, None]), ord=2) ** 2 + 1)
    for _ in range(1200):
        current = x @ coef
        penalty = coef.copy()
        penalty[0] = 0
        change = step * (x.T @ (weights * (current - np.clip(current, bounds[:, 0], bounds[:, 1]))) + penalty)
        coef -= change
        if np.linalg.norm(change) < 1e-8:
            break
    return z @ coef


def group_weights(rows):
    groups = defaultdict(lambda: defaultdict(list))
    for i, row in enumerate(rows):
        groups[row["study_id"]][row["construct_id"]].append(i)
    out = np.zeros(len(rows))
    for constructs in groups.values():
        for positions in constructs.values():
            out[positions] = 1 / (len(groups) * len(constructs) * len(positions))
    return out


def audit(snapshot, folds_path, embeddings, output):
    table = verify(snapshot)
    fold_manifest = json.loads((folds_path.parent / "homology_audit.json").read_text())
    require(fold_manifest["snapshot_manifest_sha256"] == digest(snapshot / "manifest.json"),
            "Fold audit refers to a different snapshot")
    require(fold_manifest["table_sha256"][folds_path.name] == digest(folds_path), "Fold assignments changed")
    obs = {r["observation_id"]: r for r in table["observations"] if r["task_id"] == TASK
           and r["study_id"] in STUDIES and r["candidate_status"] == "direct_full_sequence_candidate"}
    exposures = {r["exposure_id"]: r for r in table["exposures"]}
    chains = defaultdict(list)
    for row in table["chains"]:
        chains[row["construct_id"]].append(row["sequence_sha256"])
    constructs = {row["construct_id"] for row in obs.values()}
    require(all(len(chains[key]) == 1 for key in constructs), "Diagnostic requires single-chain constructs")
    groups = {key: chains[key][0] for key in constructs}

    def condition(row):
        e = exposures[row["exposure_id"]]
        return float(e["ph"]), float(e["temperature_c"]), np.log1p(float(e["duration_h"]))

    cache_meta = json.loads(Path(str(embeddings) + ".json").read_text())
    require(cache_meta["npz_sha256"] == digest(embeddings), "Frozen representation checksum differs")
    require(cache_meta["revision"] == CHECKPOINT, "Unexpected frozen representation revision")
    with np.load(embeddings, allow_pickle=False) as store:
        cache = dict(zip(store["sequence_sha256"], store["embeddings"], strict=True))
    folds = defaultdict(list)
    with folds_path.open(newline="") as handle:
        for record in csv.DictReader(handle):
            if record["identity_threshold_pct"] == "40" and record["protocol"] == "leave_study_out":
                folds[record["fold_id"]].append(record)

    results = []
    for fold in folds.values():
        train = [obs[r["observation_id"]] for r in fold if r["assignment"] == "train" and r["observation_id"] in obs]
        test = [obs[r["observation_id"]] for r in fold if r["assignment"] == "test" and r["observation_id"] in obs]
        if not test:
            continue
        train_studies = {r["study_id"] for r in train}
        missing = sum(groups[r["construct_id"]] not in cache for r in train + test)
        result = {
            "held_study": fold[0]["held_out"], "training_studies": sorted(train_studies),
            "train_rows": len(train), "test_rows": len(test), "missing_cache_rows": missing,
            "methods": {},
        }
        results.append(result)
        if len(train_studies) < 2:
            result["status"] = "fewer_than_two_independent_training_studies"
            continue
        y = np.array([interval(r) for r in train])
        truth = np.array([interval(r) for r in test])
        weights = group_weights(train)
        condition_train, condition_test = normalize(
            np.array([condition(r) for r in train]), np.array([condition(r) for r in test]),
        )
        methods = {
            "constant": (np.zeros((len(train), 0)), np.zeros((len(test), 0))),
            "condition": (condition_train, condition_test),
        }
        if not missing:
            z_train, z_test = normalize(
                np.array([cache[groups[r["construct_id"]]] for r in train]),
                np.array([cache[groups[r["construct_id"]]] for r in test]),
            )
            methods["condition_frozen_esm"] = np.hstack((condition_train, z_train)), np.hstack((condition_test, z_test))
            for rate in (0.05, 0.10, 0.15):
                mask = np.random.default_rng(13).random(z_train.shape) >= rate
                methods[f"esm_train_mask_{rate:.2f}"] = (
                    np.hstack((condition_train, z_train * mask)), np.hstack((condition_test, z_test)),
                )
        exact = truth[:, 0] == truth[:, 1]
        for method, (x_train, x_test) in methods.items():
            predicted = fit(x_train, y, weights, x_test)
            result["methods"][method] = {
                "interval_distance_pp": float(group_weights(test) @ np.abs(predicted - np.clip(predicted, *truth.T))),
                "exact_point_mae_pp": float(np.mean(np.abs(predicted[exact] - truth[exact, 0]))) if np.any(exact) else None,
                "exact_point_count": int(exact.sum()),
            }
    output.write_text(json.dumps({
        "snapshot_manifest_sha256": digest(snapshot / "manifest.json"),
        "protocol": "40% strict leave-study-out; targeted Pfam grouping as recorded in the fold audit",
        "task": TASK,
        "checkpoint": CHECKPOINT,
        "mask_semantics": "Training embeddings only; the original observations and all test features stay intact",
        "scope_limit": "Retrospective three-study diagnostic; no prospective claim or hyperparameter selection",
        "results": results,
    }, indent=2) + "\n", encoding="utf-8")
    print(f"{len(results)} study folds; {sum(bool(r['methods']) for r in results)} scored")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for field in ("snapshot", "folds", "embeddings", "output"):
        parser.add_argument(field, type=Path)
    args = parser.parse_args()
    audit(args.snapshot, args.folds, args.embeddings, args.output)
