"""Test whether a fold-local EpHod score helps predict benign enzyme retention."""

import argparse
from collections import Counter, defaultdict
import csv
import json
from pathlib import Path

import numpy as np

from audit_report_baseline import (
    CHECKPOINT, STUDIES, TASK, digest, fit, group_weights, interval, normalize,
)
from verify_dataset import require, verify

AUX_SOURCE = "ephod_zenodo_14252615"
AUX_TASK = "enzyme_catalytic_ph_optimum"


def embedding_cache(path):
    metadata = json.loads(path.with_suffix(".npz.json").read_text())
    require(metadata["npz_sha256"] == digest(path), f"{path}: cache digest changed")
    require(metadata["revision"] == CHECKPOINT, f"{path}: unexpected model revision")
    require(metadata["pooling"] == "last_hidden_state_mean_non_special_residues",
            f"{path}: incompatible pooling")
    with np.load(path, allow_pickle=False) as store:
        hashes, values = store["sequence_sha256"], store["embeddings"]
        require(values.shape == (len(hashes), 480) and np.isfinite(values).all(), f"{path}: invalid features")
        require(len(set(hashes)) == len(hashes), f"{path}: duplicate sequences")
        return dict(zip(hashes, values, strict=True))


def read_members(path, columns, hashes):
    require(hashes[path.name] == digest(path), f"{path}: fold table checksum changed")
    with path.open(newline="", encoding="utf-8") as handle:
        subset = [
            {key: row[key] for key in columns}
            for row in csv.DictReader(handle) if row["identity_threshold_pct"] == "40"
        ]
    return subset


def auxiliary_score(train, targets, seq_counts, test):
    left, right = normalize(train, test)
    weights = np.array([1 / n for n in seq_counts])
    weights /= weights.sum()
    points = np.column_stack((targets, targets))
    return fit(left, points, weights, right)


def metrics(predicted, bounds, weights):
    points = bounds[:, 0] == bounds[:, 1]
    return {
        "construct_weighted_interval_distance_pp": float(
            weights @ np.abs(predicted - np.clip(predicted, *bounds.T))
        ),
        "exact_point_mae_pp": float(np.mean(np.abs(predicted[points] - bounds[points, 0])))
        if points.any() else None,
        "exact_point_count": int(points.sum()),
    }


def audit(snapshot, folds_dir, direct_cache_path, auxiliary_cache_path, output):
    tables = verify(snapshot)
    manifest_hash = digest(snapshot / "manifest.json")
    fold_meta = json.loads((folds_dir / "homology_audit.json").read_text())
    require(fold_meta["snapshot_manifest_sha256"] == manifest_hash, "Fold audit refers to a different dataset")
    folds = defaultdict(list)
    exclusions = defaultdict(set)
    hashes = fold_meta["table_sha256"]
    for row in read_members(folds_dir / "homology_fold_assignments.csv",
                            ("fold_id", "held_out", "protocol", "observation_id", "assignment"), hashes):
        if row["protocol"] == "leave_study_out":
            folds[row["fold_id"]].append(row)
    for row in read_members(folds_dir / "homology_exclusion_groups.csv", ("fold_id", "evidence_group"), hashes):
        exclusions[row["fold_id"]].add(row["evidence_group"])
    groups = {row["observation_id"]: row["evidence_group"] for row in tables["splits"]}
    identities = defaultdict(list)
    for row in tables["chains"]:
        identities[row["construct_id"]].append(row["sequence_sha256"])

    def chain(record):
        keys = identities[record["construct_id"]]
        require(len(keys) == 1, "Ablation is defined only for checked single-chain constructs")
        return keys[0]

    exposures = {row["exposure_id"]: row for row in tables["exposures"]}

    def condition(record):
        e = exposures[record["exposure_id"]]
        return float(e["ph"]), float(e["temperature_c"]), np.log1p(float(e["duration_h"]))

    direct = {r["observation_id"]: r for r in tables["observations"]
              if r["study_id"] in STUDIES and r["task_id"] == TASK
              and r["candidate_status"] == "direct_full_sequence_candidate"}
    auxiliary = [r for r in tables["observations"] if r["source_id"] == AUX_SOURCE and r["task_id"] == AUX_TASK
                 and r["unit"] == "pH" and r["label_kind"] == "point" and r["evidence_role"] == "auxiliary"]
    frozen = embedding_cache(direct_cache_path)
    auxiliary_cache = embedding_cache(auxiliary_cache_path)
    results = []
    for fold_id, fold in sorted(folds.items()):
        train = [direct[r["observation_id"]] for r in fold if r["assignment"] == "train" and r["observation_id"] in direct]
        test = [direct[r["observation_id"]] for r in fold if r["assignment"] == "test" and r["observation_id"] in direct]
        if not test:
            continue
        train_studies = {r["study_id"] for r in train}
        permitted = [r for r in auxiliary if groups[r["observation_id"]] not in exclusions[fold_id]]
        usable = [r for r in permitted if chain(r) in auxiliary_cache]
        test_chains = {chain(r) for r in test}
        require(all(chain(r) not in test_chains for r in usable), "Auxiliary exact chain overlaps the test fold")
        result = {
            "held_study": fold[0]["held_out"], "train_rows": len(train), "test_rows": len(test),
            "eligible_auxiliary_rows": len(permitted), "auxiliary_rows_with_cache": len(usable), "methods": {},
        }
        results.append(result)
        if len(train_studies) < 2:
            result["status"] = "fewer_than_two_independent_training_studies"
            continue
        c_train, c_test = normalize(np.array([condition(r) for r in train]), np.array([condition(r) for r in test]))
        raw_train = np.array([frozen[chain(r)] for r in train])
        raw_test = np.array([frozen[chain(r)] for r in test])
        x_train, x_test = normalize(raw_train, raw_test)
        x_train = np.hstack((c_train, x_train))
        x_test = np.hstack((c_test, x_test))
        bounds = np.array([interval(r) for r in train])
        truth = np.array([interval(r) for r in test])
        weights = group_weights(train)
        testing = group_weights(test)
        result["methods"]["condition_frozen_esm"] = metrics(
            fit(x_train, bounds, weights, x_test), truth, testing,
        )
        if not usable:
            result["status"] = "auxiliary_unavailable_after_fold_exclusions"
            continue
        aux_train = np.array([auxiliary_cache[chain(row)] for row in usable])
        targets = np.array([float(row["value"]) for row in usable])
        counts = Counter(chain(row) for row in usable)
        pair_counts = [counts[chain(row)] for row in usable]
        controls = {
            "condition_frozen_esm_plus_phopt": targets,
            "condition_frozen_esm_plus_shuffled_phopt": np.random.default_rng(37).permutation(targets),
        }
        for name, aux_target in controls.items():
            predictions = auxiliary_score(aux_train, aux_target, pair_counts, np.vstack((raw_train, raw_test)))
            estimate_train, estimate_test = normalize(
                predictions[:len(train), None], predictions[len(train):, None],
            )
            y = fit(np.hstack((x_train, estimate_train)), bounds, weights, np.hstack((x_test, estimate_test)))
            result["methods"][name] = metrics(y, truth, testing)
        result["status"] = "paired_comparison_available"
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps({
        "snapshot_manifest_sha256": manifest_hash,
        "fold_audit_sha256": digest(folds_dir / "homology_audit.json"),
        "direct_embeddings_sha256": digest(direct_cache_path),
        "auxiliary_embeddings_sha256": digest(auxiliary_cache_path),
        "auxiliary_total": len(auxiliary),
        "protocol": "Retrospective 40% leave-study-out with explicit auxiliary exclusion groups.",
        "method": "Fit a separate pHopt probe on permitted references; use only its prediction as a feature.",
        "negative_control": "Shuffle auxiliary pHopt values within the selected source at seed 37.",
        "scope_limit": "Paired results only for folds with authorized auxiliary evidence. No added retention labels.",
        "results": results,
    }, indent=2) + "\n", encoding="utf-8")
    print(f"{sum(r.get('status') == 'paired_comparison_available' for r in results)}/{len(results)} comparable folds")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("snapshot", "folds_dir", "direct_cache", "auxiliary_cache", "output"):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    audit(args.snapshot, args.folds_dir, args.direct_cache, args.auxiliary_cache, args.output)
