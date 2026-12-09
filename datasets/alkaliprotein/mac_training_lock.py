"""Fit, freeze and score the alkali-only residual-activity candidates."""

from __future__ import annotations

import argparse
import csv
import hashlib
import inspect
import json
import math
import re
from collections import defaultdict
from pathlib import Path
from tempfile import TemporaryDirectory

import mac_training_baselines as baseline_code
import numpy as np
from alkali_query_inputs import optional_bound
from audit_prospective import (
    CASE_FIELDS,
    CHAIN_FIELDS,
    ENCODER_FIELDS,
    PREDICTION_CASE_FIELDS,
    by_case,
    read_rows,
)
from build_report_views import digest
from mac_training_baselines import (
    EXPOSURE_COLUMNS,
    apply_linear_parameters,
    conditions,
    fit_linear_parameters,
    fit_transform_state,
    group_weights,
    label_interval,
    load_embeddings,
    pool,
    read_table,
    transform,
)
from verify_dataset import require

TASK = "enzyme_residual_activity_after_alkali"
UNIT = "percent"
SOURCE = Path(__file__).with_name("mac_training_baselines.py")
LABEL_COLUMNS = {
    "value",
    "lower",
    "upper",
    "outcome_status",
    "label_kind",
    "measured_at",
    "qualitative_outcome",
    "pre",
    "post",
    "measurement_json",
}
SHA = re.compile(r"[0-9a-f]{64}")


def read_json(path):
    return json.loads(path.read_text(encoding="utf-8"))


def write_json(path, record):
    path.write_text(json.dumps(record, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def scoring_recipe_hash():
    symbols = (
        "number",
        "conditions",
        "transform_columns",
        "transform",
        "pool",
        "apply_linear_parameters",
    )
    constants = (
        "EXPOSURE_COLUMNS",
        "EXPOSURE_DETAILS",
        "READOUT_ALIASES",
        "CHALLENGE_COMPONENTS",
    )
    recipe = "\n".join(inspect.getsource(getattr(baseline_code, name)) for name in symbols)
    recipe += json.dumps([getattr(baseline_code, name) for name in constants])
    return hashlib.sha256(recipe.encode()).hexdigest()


def embedding_data(path):
    caches, provenance = load_embeddings([f"M3_35M={path}"])
    sidecar = provenance["M3_35M"][0]["cache"]
    require(sidecar["model"] == "35m", "Expected the reviewed 35M frozen encoder")
    return caches, {key: sidecar[key] for key in ENCODER_FIELDS}


def embedding_matrix(caches, rows, chains):
    pooled = {cid: pool(cid, chain_rows, caches, "M3_35M") for cid, chain_rows in chains.items()}
    require(
        all(pooled.get(r["construct_id"]) is not None for r in rows),
        "Every case needs a checked feature for every recorded chain",
    )
    return np.array([pooled[row["construct_id"]][0] for row in rows])


def exposure_range(rows):
    result = {}
    for key, _ in EXPOSURE_COLUMNS:
        values = [float(row[key]) for row in rows if row[key]]
        result[key] = [min(values), max(values)] if values else None
    return result


def score_arrays(artifact, rows, matrix=None):
    condition_values, categories = zip(*(conditions(row) for row in rows), strict=True)
    design = transform(np.array(condition_values), categories, artifact["condition_transform"])
    if matrix is not None:
        vector_features = transform(matrix, None, artifact["embedding_transform"])
        design = np.column_stack((design, vector_features))
    return apply_linear_parameters(design, **artifact["model_parameters"])


def assess_calibration(baseline, baseline_metrics, model_names, primary_ids, frozen_hash):
    require(
        baseline_metrics["views_manifest_sha256"] == frozen_hash,
        "Retrospective calibration diagnostic uses a different frozen view",
    )
    require(baseline_metrics["identity_threshold_pct"] == 40, "Expected the primary 40% folds")
    require(
        digest(baseline) == baseline_metrics["prediction_table_sha256"],
        "Baseline predictions differ from their declared checksum",
    )
    scores = {model: defaultdict(list) for model in model_names}
    seen = {model: set() for model in model_names}
    with baseline.open(encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle):
            model = row["model"]
            if (
                row["task_id"] != TASK
                or row["cohort"] != "matched_esm2"
                or row["protocol"] != "joint_strict"
                or model not in scores
            ):
                continue
            oid = row["observation_id"]
            require(oid not in seen[model], f"Repeated held observation for {model}: {oid}")
            seen[model].add(oid)
            val = float(row["prediction"])
            lo = optional_bound(row["lower"], -np.inf)
            hi = optional_bound(row["upper"], np.inf)
            scores[model][row["group_id"]].append(abs(val - min(max(val, lo), hi)))
    result = {}
    for model, groups in scores.items():
        require(
            seen[model] == primary_ids and groups, f"Incomplete calibration diagnostic: {model}"
        )
        group_maxima = sorted(max(errors) for errors in groups.values())
        group_count = len(group_maxima)
        conformal_rank = math.ceil((group_count + 1) * 0.90)
        result[model] = {
            "retrospective_groups": group_count,
            "observations": sum(map(len, groups.values())),
            "sorted_group_max_interval_errors_pp": group_maxima,
            "rank_required_for_90pct_group_split_conformal": conformal_rank,
            "finite_rank_available": conformal_rank <= group_count,
        }
    return result


def freeze(views, baseline, embedding, output):
    manifest_path = views / "views_manifest.json"
    manifest = read_json(manifest_path)
    view_hash = digest(manifest_path)
    rows = [
        row
        for row in read_table(views, "observations.csv", manifest)
        if row["model_eligible"] == "true" and row["task_id"] == TASK and row["unit"] == UNIT
    ]
    require(rows, "No eligible primary-endpoint observations")
    primary_ids = {row["observation_id"] for row in rows}
    develop = {
        row["observation_id"]
        for row in read_table(views, "split_manifest.csv", manifest)
        if row["protocol"] == "snapshot_partition" and row["partition"] == "development"
    }
    require(primary_ids <= develop, "The model lock only accepts development rows")
    ids = {row["construct_id"] for row in rows}
    chains = {
        row["construct_id"]: json.loads(row["chains_json"])
        for row in read_table(views, "constructs.csv", manifest)
        if row["construct_id"] in ids
    }
    caches, encoder = embedding_data(embedding)
    matrix = embedding_matrix(caches, rows, chains)
    numeric, category = zip(*(conditions(row) for row in rows), strict=True)
    condition_state = fit_transform_state(np.array(numeric), category)
    embedding_state = fit_transform_state(matrix)
    design = transform(np.array(numeric), category, condition_state)
    with_sequences = np.column_stack((design, transform(matrix, None, embedding_state)))
    bounds = np.array([label_interval(row) for row in rows])
    weights = group_weights(rows)
    shared = {
        "schema_version": 1,
        "task_id": TASK,
        "unit": UNIT,
        "use": "frozen_research_candidate",
        "development_manifest_sha256": manifest["snapshot_manifest_sha256"],
        "views_manifest_sha256": view_hash,
        "training_code_sha256": digest(SOURCE),
        "scoring_recipe_sha256": scoring_recipe_hash(),
        "lock_code_sha256": digest(Path(__file__)),
        "numpy_version": np.__version__,
        "training_rows": len(rows),
        "training_studies": len({row["study_id"] for row in rows}),
        "training_constructs": len(ids),
        "observed_exposure_ranges": exposure_range(rows),
        "condition_transform": condition_state,
    }
    require(not output.exists(), "Candidate directory already exists")
    output.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=output.parent) as temporary:
        stage = Path(temporary) / "model-lock"
        stage.mkdir()
        write_locks(
            stage,
            shared,
            rows,
            weights,
            bounds,
            design,
            with_sequences,
            matrix,
            embedding_state,
            encoder,
            baseline,
            embedding,
        )
        stage.rename(output)


def write_locks(
    output,
    shared,
    rows,
    weights,
    bounds,
    design,
    with_sequences,
    matrix,
    embedding_state,
    encoder,
    baseline,
    embedding,
):
    locks = {}
    for model, features, ep in (
        ("M1", design, {}),
        (
            "M3_35M",
            with_sequences,
            {
                "embedding_transform": embedding_state,
                "encoder": encoder,
                "training_embedding_sha256": digest(embedding),
            },
        ),
    ):
        coef, center, scale = fit_linear_parameters(features, bounds, weights, UNIT)
        artifact = dict(
            shared,
            model=model,
            model_parameters={
                "coef": coef.tolist(),
                "center": center,
                "scale": scale,
            },
            **ep,
        )
        path = output / f"{model}.json"
        write_json(path, artifact)
        restored = score_arrays(read_json(path), rows, matrix if ep else None)
        original = apply_linear_parameters(features, coef, center, scale)
        require(np.array_equal(restored, original), "Reloaded scorer changed predictions")
        locks[model] = {
            "model_sha256": digest(path),
            "roundtrip_rows": len(restored),
            "max_roundtrip_difference_pp": float(np.max(abs(restored - original))),
        }
    calibration = assess_calibration(
        baseline / "development_predictions.csv",
        read_json(baseline / "development_metrics.json"),
        locks,
        {row["observation_id"] for row in rows},
        shared["views_manifest_sha256"],
    )
    write_json(
        output / "lock_manifest.json",
        {
            **{
                k: shared[k]
                for k in (
                    "development_manifest_sha256",
                    "views_manifest_sha256",
                    "training_code_sha256",
                    "scoring_recipe_sha256",
                    "lock_code_sha256",
                    "training_rows",
                )
            },
            "models": locks,
            "primary_reference": "M1",
            "sequence_candidate": "M3_35M",
            "retrospective_group_error_diagnostic": calibration,
            "prospective_status": "no_external_measurements",
            "deployment_status": "research_replay_only",
            "calibration_status": "no_interval_claim_held_groups_insufficient_and_retrospective",
        },
    )


def load_score_inputs(path):
    rows = read_rows(str(path), path.read_bytes(), PREDICTION_CASE_FIELDS)
    require(rows, "The scoring file has no cases")
    require(not LABEL_COLUMNS.intersection(rows[0]), "The scoring input must be outcome-blinded")
    by_case(rows, "scoring input")
    for row in rows:
        require(
            row["task_id"] == TASK and row["unit"] == UNIT,
            f"{row['case_id']}: unsupported endpoint or unit",
        )
        for key in ("condition_id", "construct_id", "denominator"):
            require(row[key].strip(), f"{row['case_id']}: {key} is required")
    return rows


def prospective_chains(path, rows):
    selected = {row["construct_id"] for row in rows}
    chain_rows = read_rows(
        str(path),
        path.read_bytes(),
        CHAIN_FIELDS,
    )
    groups = defaultdict(list)
    for row in chain_rows:
        cid, fingerprint = row["construct_id"], row["sequence_sha256"]
        if cid not in selected:
            continue
        sequence = row["sequence"]
        require(sequence and SHA.fullmatch(fingerprint), f"{cid}: missing sequence or checksum")
        require(
            hashlib.sha256(sequence.encode("ascii")).hexdigest() == fingerprint,
            f"{cid}: sequence checksum mismatch",
        )
        require(
            not row["copy_number"] or int(row["copy_number"]) > 0,
            f"{cid}: copy number must be positive when supplied",
        )
        groups[cid].append(row)
    require(groups.keys() == selected, "Chain evidence missing for a scored construct")
    return groups


def prediction_input_receipt(artifact_path, cases, chains_path, embedding):
    require(chains_path is not None, "An input receipt requires the assayed chains file")
    record = {
        "schema_version": 1,
        "model_sha256": digest(artifact_path),
        "model_lock_manifest_sha256": digest(artifact_path.with_name("lock_manifest.json")),
        "cases_sha256": digest(cases),
        "chains_sha256": digest(chains_path),
    }
    if embedding is not None:
        record["embedding"] = {
            "filename": embedding.name,
            "sha256": digest(embedding),
            "metadata_sha256": digest(embedding.with_suffix(embedding.suffix + ".json")),
        }
    return record


def predict(artifact_path, cases, output, embedding=None, chains_path=None, input_receipt=None):
    manifest = read_json(artifact_path.with_name("lock_manifest.json"))
    artifact = read_json(artifact_path)
    model = artifact["model"]
    require(
        digest(artifact_path) == manifest["models"][model]["model_sha256"],
        "Model file does not match its lock manifest",
    )
    require(
        artifact["scoring_recipe_sha256"] == scoring_recipe_hash(),
        "Scoring recipe changed since the model was frozen",
    )
    receipt = None
    used_embedding = embedding if model == "M3_35M" else None
    if input_receipt is not None:
        require(
            input_receipt.resolve() != output.resolve() and not input_receipt.exists(),
            "Input receipt must have a separate, unused output path",
        )
        receipt = prediction_input_receipt(artifact_path, cases, chains_path, used_embedding)
    rows = load_score_inputs(cases)
    matrix = None
    if model == "M3_35M":
        require(embedding and chains_path, "The sequence candidate requires chains and embeddings")
        caches, encoder = embedding_data(embedding)
        require(artifact["encoder"] == encoder, "Inference encoder differs from the locked recipe")
        matrix = embedding_matrix(caches, rows, prospective_chains(chains_path, rows))
    elif receipt is not None:
        prospective_chains(chains_path, rows)
    predictions = score_arrays(artifact, rows, matrix)
    require(np.isfinite(predictions).all(), "Nonfinite prediction")
    if receipt is not None:
        require(
            receipt == prediction_input_receipt(artifact_path, cases, chains_path, used_embedding),
            "A prediction input changed during scoring",
        )
    output.parent.mkdir(parents=True, exist_ok=True)
    with output.open("x", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=[*CASE_FIELDS, "prediction"], lineterminator="\n"
        )
        writer.writeheader()
        for row, value in zip(rows, predictions, strict=True):
            writer.writerow({**{key: row[key] for key in CASE_FIELDS}, "prediction": float(value)})
    if receipt is not None:
        receipt["prediction_sha256"] = digest(output)
        input_receipt.parent.mkdir(parents=True, exist_ok=True)
        with input_receipt.open("x", encoding="utf-8") as handle:
            json.dump(receipt, handle, indent=2, allow_nan=False)
            handle.write("\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="action", required=True)
    f = sub.add_parser("freeze")
    for name in ("views", "baseline", "embedding", "output"):
        f.add_argument(name, type=Path)
    p = sub.add_parser("predict")
    for name in ("artifact", "cases", "output"):
        p.add_argument(name, type=Path)
    p.add_argument("--embedding", type=Path)
    p.add_argument("--chains", type=Path)
    p.add_argument(
        "--input-receipt",
        type=Path,
        help="Optional prediction input receipt for prospective registration. Requires --chains.",
    )
    a = parser.parse_args()
    if a.action == "freeze":
        freeze(a.views, a.baseline, a.embedding, a.output)
    else:
        predict(a.artifact, a.cases, a.output, a.embedding, a.chains, a.input_receipt)
