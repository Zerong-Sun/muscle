"""Measure independent transfer coverage on the expansion report's enzyme panel."""

import argparse
from collections import defaultdict
import csv
import json
from pathlib import Path

import numpy as np

from audit_report_baseline import STUDIES, TASK, fit, group_weights, interval, normalize
from build_report_views import digest
from verify_dataset import require, verify

CONDITION_FIELDS = ("ph", "temperature_c", "duration_h")
COMPOSITION_GROUPS = ("DE", "KR", "AILMFWVY", "NQ", "C", "GP")


def composition(sequence):
    return [np.log1p(len(sequence)), *(
        sum(sequence.count(residue) for residue in group) / len(sequence)
        for group in COMPOSITION_GROUPS
    )]


def condition_coverage(train, test, exposures):
    def values(row):
        exposure = exposures[row["exposure_id"]]
        return tuple(float(exposure[field]) for field in CONDITION_FIELDS)

    coordinates = [values(row) for row in train]
    readouts = {row["readout_id"] for row in train}
    protocols = {row["exposure_id"] for row in train}
    if not coordinates:
        return {"test_rows": len(test), "training_support_available": False}

    ranges = [(min(axis), max(axis)) for axis in zip(*coordinates, strict=True)]
    return {
        "test_rows": len(test),
        "training_support_available": True,
        "exact_shared_ph_temperature_time": sum(values(row) in coordinates for row in test),
        "inside_all_training_condition_ranges": sum(
            all(lo <= value <= hi for value, (lo, hi) in zip(values(row), ranges, strict=True)) for row in test
        ),
        "shared_normalized_exposure": sum(row["exposure_id"] in protocols for row in test),
        "shared_normalized_readout": sum(row["readout_id"] in readouts for row in test),
        "outside_training_range_by_axis": {
            field: sum(not (lo <= values(row)[i] <= hi) for row in test)
            for i, (field, (lo, hi)) in enumerate(zip(CONDITION_FIELDS, ranges, strict=True))
        },
    }


def compare(train, test, exposures, sequences):
    def features(rows):
        conditions = []
        chain_features = []
        for row in rows:
            exposure = exposures[row["exposure_id"]]
            conditions.append([
                float(exposure["ph"]), float(exposure["temperature_c"]), np.log1p(float(exposure["duration_h"])),
            ])
            chain_features.append(composition(sequences[row["construct_id"]]))
        return np.array(conditions), np.array(chain_features)

    condition_train, composition_train = features(train)
    condition_test, composition_test = features(test)
    x_train, x_test = normalize(condition_train, condition_test)
    c_train, c_test = normalize(composition_train, composition_test)
    bounds = np.array([interval(row) for row in train])
    truth = np.array([interval(row) for row in test])
    weights = group_weights(train)
    test_weights = group_weights(test)
    distances = {}
    for name, (prepared_train, prepared_test) in {
        "condition": (x_train, x_test),
        "condition_with_chain_composition": (np.hstack((x_train, c_train)), np.hstack((x_test, c_test))),
    }.items():
        prediction = fit(prepared_train, bounds, weights, prepared_test)
        distances[name] = float(test_weights @ np.abs(prediction - np.clip(prediction, *truth.T)))
    return distances


def audit(snapshot, fold_table, output):
    tables = verify(snapshot)
    snapshot_hash = digest(snapshot / "manifest.json")
    assignment_hash = digest(fold_table)
    fold_manifest = json.loads((fold_table.parent / "homology_audit.json").read_text(encoding="utf-8"))
    require(fold_manifest["snapshot_manifest_sha256"] == snapshot_hash, "Fold audit refers to a different snapshot")
    require(fold_manifest["table_sha256"][fold_table.name] == assignment_hash, "Fold assignments changed")

    panel = {
        row["observation_id"]: row for row in tables["observations"]
        if row["study_id"] in STUDIES and row["task_id"] == TASK
        and row["candidate_status"] == "direct_full_sequence_candidate"
    }
    require(panel and all(row["unit"] == "percent" for row in panel.values()), "Expected residual activity percent panel")
    exposures = {row["exposure_id"]: row for row in tables["exposures"]}
    chains = defaultdict(list)
    for row in tables["chains"]:
        chains[row["construct_id"]].append(row["sequence"])
    constructs = {row["construct_id"] for row in panel.values()}
    require(all(len(chains[key]) == 1 for key in constructs), "Expected single-chain panel")
    sequences = {construct: chains[construct][0] for construct in constructs}

    folds = defaultdict(dict)
    with fold_table.open(newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle):
            observation_id = row["observation_id"]
            if observation_id in panel:
                key = int(row["identity_threshold_pct"]), row["protocol"], row["held_out"]
                require(observation_id not in folds[key], "Duplicate observation in fold")
                folds[key][observation_id] = row["assignment"]

    by_test = defaultdict(dict)
    for (threshold, protocol, held), assignments in sorted(folds.items()):
        tests = tuple(sorted(key for key, assignment in assignments.items() if assignment == "test"))
        if tests:
            require(assignments.keys() == panel.keys(), "Fold does not cover the panel")
            by_test[threshold, tests][protocol] = (held, assignments)

    results = []
    for (threshold, tests), matched in by_test.items():
        require(matched.keys() == {"leave_study_out", "leave_family_out"},
                "The report panel no longer has a one-to-one family/study test split")
        held_study, study = matched["leave_study_out"]
        held_family, family = matched["leave_family_out"]
        rows = [panel[key] for key, state in study.items() if state == "train"]
        test = [panel[key] for key in tests]
        train_studies = {row["study_id"] for row in rows}
        train_families = {row["family_id"] for row in rows}
        result = {
            "homology_threshold_pct": threshold,
            "held_study": held_study,
            "held_family": held_family,
            "same_observation_assignments_for_both_protocols": study == family,
            "training_studies": sorted(train_studies),
            "training_families": sorted(train_families),
            "test_families_seen_in_study_fold_training": sorted(train_families & {row["family_id"] for row in test}),
            "training_rows": len(rows),
            "condition_and_readout_support": condition_coverage(rows, test, exposures),
        }
        if threshold == 40 and len(train_studies) >= 2:
            result["interval_distance_pp"] = compare(rows, test, exposures, sequences)
        results.append(result)

    study_families = {
        study: sorted({row["family_id"] for row in panel.values() if row["study_id"] == study})
        for study in sorted(STUDIES)
    }
    report = {
        "snapshot_manifest_sha256": snapshot_hash,
        "fold_assignment_sha256": assignment_hash,
        "task": TASK,
        "panel_rows": len(panel),
        "panel_constructs": len(constructs),
        "study_families": study_families,
        "composition_features": ["log1p_chain_length", *(f"fraction_{group}" for group in COMPOSITION_GROUPS)],
        "results": results,
    }
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(f"{len(panel)} observations; {len(results)} paired study/family split checks")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("snapshot", "fold_table", "output"):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    audit(args.snapshot, args.fold_table, args.output)
