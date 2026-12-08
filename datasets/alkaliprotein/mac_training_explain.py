"""Explain the locked alkali predictors on the original strict development folds."""

import argparse
import csv
import json
from collections import Counter, defaultdict
from pathlib import Path
from zipfile import ZipFile

import numpy as np
from audit_prospective import audit
from build_report_views import digest
from mac_training_baselines import (
    CHALLENGE_COMPONENTS,
    EXPOSURE_COLUMNS,
    EXPOSURE_DETAILS,
    READOUT_ALIASES,
    conditions,
    fit,
    fit_transform_state,
    group_weights,
    label_interval,
    read_table,
    transform,
)
from mac_training_lock import TASK, UNIT, embedding_data, embedding_matrix, scoring_recipe_hash
from verify_dataset import require

BLOCKS = (
    "exposure_ph",
    "exposure_temperature",
    "exposure_time_cycles",
    "exposure_chemistry",
    "readout_recovery",
    "reference",
    "sequence_embedding",
)
CATEGORICAL_BLOCKS = (
    "reference",
    "exposure_chemistry",
    "exposure_chemistry",
    "exposure_chemistry",
    "readout_recovery",
)
MODELS = ("M1", "M3_35M")
INFLUENCE = "mean_absolute_centered_contribution_pp"
DELTA = "interval_mae_delta_drop_minus_full_pp"


def read_json(path):
    return json.loads(path.read_text(encoding="utf-8"))


def write_csv(path, rows):
    require(rows, f"Empty output: {path}")
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def numeric_blocks():
    groups = []
    for name, _ in (*EXPOSURE_COLUMNS, *EXPOSURE_DETAILS):
        if name == "exposure_ph":
            groups.append("exposure_ph")
        elif "temperature" in name:
            groups.append("exposure_temperature")
        elif "duration" in name or "contact" in name or "cycle" in name:
            groups.append("exposure_time_cycles")
        else:
            groups.append("exposure_chemistry")
    return (
        groups
        + ["readout_recovery"] * len(READOUT_ALIASES)
        + ["exposure_chemistry"] * len(CHALLENGE_COMPONENTS)
    )


def active_blocks(state):
    observed = [
        group for group, present in zip(numeric_blocks(), state["observed"], strict=True) if present
    ]
    missing = [
        group
        for group, present in zip(observed, state["missing_indicators"], strict=True)
        if present
    ]
    categorical = [
        group
        for group, levels in zip(CATEGORICAL_BLOCKS, state["category_levels"], strict=True)
        for _ in levels
    ]
    names = np.array(observed + missing + categorical)
    return names[np.asarray(state["keep"], dtype=bool)]


def condition_matrix(rows):
    values, categories = zip(*(conditions(row) for row in rows), strict=True)
    return np.array(values), categories


def interval_distance(prediction, bounds):
    return np.abs(prediction - np.clip(prediction, bounds[:, 0], bounds[:, 1]))


def bounds_for(rows):
    return np.array([label_interval(row) for row in rows])


def condition_support(rows):
    values, _ = condition_matrix(rows)
    fields = [
        *(key for key, _ in (*EXPOSURE_COLUMNS, *EXPOSURE_DETAILS)),
        *("/".join(aliases) for aliases, _ in READOUT_ALIASES),
        *(f"formulation_indicator:{item}" for item in CHALLENGE_COMPONENTS),
    ]
    output = []
    for index, (field, block) in enumerate(zip(fields, numeric_blocks(), strict=True)):
        column = values[:, index]
        valid = np.isfinite(column)
        studies = {row["study_id"] for row, known in zip(rows, valid, strict=True) if known}
        output.append(
            {
                "field": field,
                "block": block,
                "known_rows": int(valid.sum()),
                "known_studies": len(studies),
                "distinct_known_values": len(np.unique(column[valid])),
            }
        )
    return output


def study_macro(values, rows):
    group_values = defaultdict(list)
    for value, row in zip(values, rows, strict=True):
        group_values[row["study_id"]].append(value)
    return float(np.mean([np.mean(group) for group in group_values.values()]))


def inspect_locked(model_dir, rows, cache_matrix, lock, populated):
    numbers, categories = condition_matrix(rows)
    summaries = []
    for model in MODELS:
        artifact_path = model_dir / f"{model}.json"
        require(
            digest(artifact_path) == lock["models"][model]["model_sha256"],
            f"{model}: locked model digest changed",
        )
        artifact = read_json(artifact_path)
        require(
            artifact["views_manifest_sha256"] == lock["views_manifest_sha256"],
            f"{model}: view hash differs from lock",
        )
        state = artifact["condition_transform"]
        design = transform(numbers, categories, state)
        names = active_blocks(state)
        if model == "M3_35M":
            require(artifact["encoder"] == populated, "35M checkpoint differs from lock")
            vectors = transform(cache_matrix, None, artifact["embedding_transform"])
            design = np.column_stack((design, vectors))
            names = np.r_[names, ["sequence_embedding"] * vectors.shape[1]]
        parameters = artifact["model_parameters"]
        coefficient = np.array(parameters["coef"])[1:] * parameters["scale"]
        require(len(names) == len(coefficient), "Could not reconstruct the locked design")
        for block in BLOCKS:
            selected = names == block
            influence = design[:, selected] @ coefficient[selected]
            summaries.append(
                {
                    "model": model,
                    "block": block,
                    "active_columns": int(selected.sum()),
                    "rows": len(rows),
                    INFLUENCE: study_macro(np.abs(influence), rows),
                }
            )
    return summaries


def baseline_reference(path, views_sha):
    control = read_json(path.parent / "development_metrics.json")
    require(control["views_manifest_sha256"] == views_sha, "Wrong baseline development freeze")
    require(
        control["prediction_table_sha256"] == digest(path), "Baseline prediction digest changed"
    )
    reference = {}
    with path.open("r", encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle):
            if (
                row["task_id"] == TASK
                and row["model"] in MODELS
                and row["protocol"] == "joint_strict"
                and row["cohort"] == "matched_esm2"
            ):
                key = row["fold_id"], row["observation_id"], row["model"]
                require(key not in reference, "Duplicate retrospective model prediction")
                reference[key] = float(row["prediction"])
    return reference


def strict_by_group(views, views_manifest, observations, matrix_by_id, reference):
    folds = defaultdict(list)
    for row in read_table(views, "split_manifest.csv", views_manifest):
        if (
            row["protocol"] == "joint_strict"
            and row["identity_threshold_pct"] == "40"
            and row["observation_id"] in observations
        ):
            require(row["partition"] == "development", "Ablations require development labels")
            folds[row["fold_id"]].append(row)
    ablations = []
    expected = set(reference)
    for fold_id, members in sorted(folds.items()):
        training = [
            observations[r["observation_id"]] for r in members if r["assignment"] == "train"
        ]
        held = [
            observations[r["observation_id"]]
            for r in members
            if r["assignment"] == "test" and r["scorable"] == "true"
        ]
        if not held:
            continue
        train_ids = {r["observation_id"] for r in training}
        held_ids = {r["observation_id"] for r in held}
        training_groups = {r["group_id"] for r in members if r["observation_id"] in train_ids}
        held_groups = {r["group_id"] for r in members if r["observation_id"] in held_ids}
        require(
            len(held_groups) == 1 and not held_groups & training_groups,
            f"{fold_id}: violated strict connected groups",
        )
        train_num, train_cat = condition_matrix(training)
        held_num, held_cat = condition_matrix(held)
        state = fit_transform_state(train_num, train_cat)
        names = active_blocks(state)
        train_conditions = transform(train_num, train_cat, state)
        held_conditions = transform(held_num, held_cat, state)
        train_vector = np.array([matrix_by_id[row["observation_id"]] for row in training])
        held_vector = np.array([matrix_by_id[row["observation_id"]] for row in held])
        vector_state = fit_transform_state(train_vector)
        train_vector = transform(train_vector, None, vector_state)
        held_vector = transform(held_vector, None, vector_state)
        train_bounds, held_bounds = bounds_for(training), bounds_for(held)
        weights = group_weights(training)
        for model in MODELS:
            train_x, held_x, blocks = train_conditions, held_conditions, names
            if model == "M3_35M":
                train_x = np.column_stack((train_conditions, train_vector))
                held_x = np.column_stack((held_conditions, held_vector))
                blocks = np.r_[names, ["sequence_embedding"] * train_vector.shape[1]]
            full = fit(train_x, held_x, train_bounds, weights, UNIT)
            keys = [(fold_id, row["observation_id"], model) for row in held]
            archived = np.array([reference[key] for key in keys])
            require(
                np.allclose(full, archived, rtol=0, atol=1e-9),
                f"{fold_id}/{model}: full design does not reproduce the frozen benchmark",
            )
            expected.difference_update(keys)
            full_errors = interval_distance(full, held_bounds)
            for block in BLOCKS:
                selected = blocks == block
                dropped = fit(
                    train_x[:, ~selected], held_x[:, ~selected], train_bounds, weights, UNIT
                )
                reduced_errors = interval_distance(dropped, held_bounds)
                ablations.append(
                    {
                        "fold_id": fold_id,
                        "held_group": next(iter(held_groups)),
                        "model": model,
                        "block": block,
                        "active_columns": int(selected.sum()),
                        "held_rows": len(held),
                        "held_studies": len({row["study_id"] for row in held}),
                        "held_families": "|".join(sorted({row["family_id"] for row in held})),
                        "full_interval_mae_pp": float(full_errors.mean()),
                        "dropped_interval_mae_pp": float(reduced_errors.mean()),
                        DELTA: float((reduced_errors - full_errors).mean()),
                    }
                )
    require(reference and not expected, "Did not reproduce all strict control predictions")
    return ablations


def summarize(rows):
    grouped = defaultdict(list)
    for row in rows:
        grouped[row["model"], row["block"]].append(row)
    reports = []
    for (model, block), group in sorted(grouped.items()):
        group = sorted(group, key=lambda row: row["held_group"])
        values = np.array([row[DELTA] for row in group])
        rng = np.random.default_rng(20261207)
        resampled = rng.choice(values, size=(2000, len(values)), replace=True).mean(axis=1)
        interval = np.quantile(resampled, [0.025, 0.975]) if len(values) >= 5 else ()
        reports.append(
            {
                "model": model,
                "block": block,
                "held_groups": len(group),
                "groups_with_feature_variation_in_train": sum(
                    row["active_columns"] > 0 for row in group
                ),
                DELTA: float(values.mean()),
                "group_bootstrap_95pct_pp": list(map(float, interval)),
            }
        )
    return reports


def inspect_external(workspace, snapshot, rows, frozen_rows, model_dir, extra_roots):
    roots = [workspace / "outputs", workspace / "datasets", *extra_roots]
    file_stems = ("registration.json", "results_manifest.json", "results.csv", "cohort.csv")
    individual_hits = {name: set() for name in file_stems}
    for directory in roots:
        for name in file_stems:
            individual_hits[name].update(path.parent.resolve() for path in directory.rglob(name))
    directories = set.union(*individual_hits.values())
    packages = [
        dir_
        for dir_ in directories
        if (dir_ / "registration.json").is_file() and (dir_ / "results.csv").is_file()
    ]
    packages_reviewed = []
    verified_measured = 0
    for directory in sorted(packages):
        record = read_json(directory / "registration.json")
        model = next(
            (
                model_dir / f"{name}.json"
                for name in MODELS
                if digest(model_dir / f"{name}.json") == record.get("model_sha256")
            ),
            None,
        )
        if model is None:
            continue
        external = audit(snapshot, directory, model_artifact=model)
        measured = sum(external.get("quantitative_rows_by_family", {}).values())
        verified_measured += measured
        packages_reviewed.append(
            {
                "path": str(directory),
                "audit_status": external["status"],
                "quantitative_outcomes": measured,
            }
        )

    report_paths = (
        (
            "archived_independent_enzyme_validation",
            "outputs/alkali-next/enzyme-independent-validation/README.md",
        ),
        (
            "archived_family_enzyme_validation",
            "outputs/alkali-next/enzyme-family-validation/README.md",
        ),
        ("archived_unqualified_measurements", "outputs/alkali-db-v0.2/held_measurements.csv"),
        (
            "earlier_reference_candidate_binding",
            "outputs/alkaliprotein/report-readiness-v0.6.2-affitin/prospective_candidate_binding.json",
        ),
    )
    evidence = {}
    for key, name in report_paths:
        path = workspace / name
        if path.is_file():
            evidence[key] = {"path": str(path), "sha256": digest(path)}
    archived_held = workspace / "outputs/alkali-db-v0.2/held_measurements.csv"
    if archived_held.is_file():
        with archived_held.open(encoding="utf-8", newline="") as handle:
            old = list(csv.DictReader(handle))
        evidence["archived_unqualified_measurements"]["rows"] = len(old)
        evidence["archived_unqualified_measurements"]["hold_reasons"] = dict(
            Counter(r["hold_reason"] for r in old)
        )
        evidence["archived_unqualified_measurements"]["construct_exclusion_reasons"] = dict(
            Counter(r["exclusion_reason"] for r in old)
        )
    source_refs = workspace / "outputs/alkaliprotein/source-inputs/held-out-reference"
    archive = workspace / "outputs/alkaliprotein/source-inputs/alkali_data_expansion_package.zip"
    if archive.is_file():
        with ZipFile(archive) as package:
            expansion_hits = sorted(
                {Path(name).name for name in package.namelist()} & set(file_stems)
            )
        evidence["expanded_historical_source_package"] = {
            "path": str(archive),
            "sha256": digest(archive),
            "registration_filename_hits": expansion_hits,
        }
    prospective = audit(snapshot)
    development_histogram = Counter(
        row["model_eligible"] for row in rows if row["task_id"] == TASK and row["unit"] == UNIT
    )
    return {
        "development_snapshot": prospective,
        "local_search_roots": [
            str(directory.resolve()) for directory in roots if directory.exists()
        ],
        "registration_filename_hits": {
            name: len(directories) for name, directories in individual_hits.items()
        },
        "directories_with_registration_and_results": len(packages),
        "packages_matching_current_model": packages_reviewed,
        "current_model_registered_quantitative_results_found": verified_measured,
        "archive_evidence": evidence,
        "archival_reference_records": len(list(source_refs.glob("*.json"))),
        "standard_residual_activity_percent_rows_in_development": dict(development_histogram),
        "historical_xynr_rows_now_in_current_fit": sum(
            row["study_id"] == "10.1038/s41598-024-57819-z" for row in frozen_rows
        ),
        "interpretation": [
            "Archived independent evaluations used previously reviewed public measurements.",
            "Older hold inventories contain excluded observations and assay-control evidence.",
            "Reference sequences and domain profiles provide no measured prospective labels.",
            "Local absence is limited to the enumerated data and roots.",
        ],
    }


def run(args):
    view_path = args.views / "views_manifest.json"
    views_sha = digest(view_path)
    views_manifest = read_json(view_path)
    lock = read_json(args.model_dir / "lock_manifest.json")
    require(views_sha == lock["views_manifest_sha256"], "Wrong development view for locked models")
    require(scoring_recipe_hash() == lock["scoring_recipe_sha256"], "Scoring recipe changed")
    all_rows = read_table(args.views, "observations.csv", views_manifest)
    rows = [
        row
        for row in all_rows
        if row["task_id"] == TASK and row["unit"] == UNIT and row["model_eligible"] == "true"
    ]
    require(len(rows) == lock["training_rows"], "Training counts differ between views and lock")
    ids = {row["construct_id"] for row in rows}
    chains = {
        row["construct_id"]: json.loads(row["chains_json"])
        for row in read_table(args.views, "constructs.csv", views_manifest)
        if row["construct_id"] in ids
    }
    caches, encoder = embedding_data(args.embedding)
    locked_35m = read_json(args.model_dir / "M3_35M.json")
    require(
        locked_35m["training_embedding_sha256"] == digest(args.embedding),
        "Embedding cache differs from lock",
    )
    matrix = embedding_matrix(caches, rows, chains)
    by_observation = {row["observation_id"]: row for row in rows}
    row_vectors = dict(zip(by_observation, matrix, strict=True))
    reference = baseline_reference(args.baseline, views_sha)
    locked = inspect_locked(args.model_dir, rows, matrix, lock, encoder)
    ablations = strict_by_group(args.views, views_manifest, by_observation, row_vectors, reference)

    args.output.mkdir(parents=True, exist_ok=True)
    locked_path = args.output / "locked_model_contributions.csv"
    ablations_path = args.output / "held_block_ablation_by_group.csv"
    write_csv(locked_path, locked)
    write_csv(ablations_path, ablations)
    report = {
        "views_manifest_sha256": views_sha,
        "lock_manifest_sha256": digest(args.model_dir / "lock_manifest.json"),
        "baseline_prediction_sha256": digest(args.baseline),
        "fitted_contribution_table_sha256": digest(locked_path),
        "held_ablation_table_sha256": digest(ablations_path),
        "benchmark_predictions_replayed": len(reference),
        "method": {
            "locked_contribution": "Mean absolute additive contribution relative to the training "
            "center, macro by study over the full-fit training observations.",
            "held_ablation": "Fit each original training fold, drop one trained feature block, "
            "and refit its coefficients without changing the other feature scales.",
            "held_metric": "Group-macro interval MAE after block removal minus the full model MAE. "
            "A positive change favors the block in the observed comparisons.",
            "uncertainty": "Two thousand paired resamples of the five original connected groups.",
            "limitations": "Small retrospective sample and correlated protocol blocks. Variation "
            "and missingness are part of the recorded assays. Contributions and "
            "ablation differences are predictive associations.",
        },
        "locked_model_contributions": locked,
        "condition_numeric_support": condition_support(rows),
        "strict_held_group_block_ablation": summarize(ablations),
    }
    external = inspect_external(
        Path(__file__).resolve().parents[2],
        args.snapshot,
        all_rows,
        rows,
        args.model_dir,
        args.search_root,
    )
    for name, data in (
        ("explanation_report.json", report),
        ("external_scope_audit.json", external),
    ):
        (args.output / name).write_text(
            json.dumps(data, indent=2, allow_nan=False) + "\n",
            encoding="utf-8",
        )
    print(
        f"Replayed {len(reference)} locked-model cross-validation predictions and "
        f"evaluated {len(ablations)} block/group comparisons."
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("views", "snapshot", "model_dir", "baseline", "embedding", "output"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--search-root", type=Path, action="append", default=[])
    run(parser.parse_args())
