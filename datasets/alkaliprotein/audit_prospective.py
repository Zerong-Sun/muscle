"""Check a private prospective evaluation against its frozen development snapshot."""

import argparse
import csv
import json
import math
import re
from collections import defaultdict
from datetime import UTC, datetime
from hashlib import file_digest, sha256
from io import StringIO
from pathlib import Path

from build_dataset import EXPOSURE_FIELDS
from verify_dataset import LABEL_FIELDS, require, verify

SHA256 = re.compile(r"[0-9a-f]{64}")
CASE_FIELDS = ("case_id", "condition_id", "task_id", "unit")
COHORT_FIELDS = (*CASE_FIELDS, "family_id", "parent_id", "sequence_sha256", "family_evidence")
RESULT_FIELDS = (
    *CASE_FIELDS,
    "outcome_status",
    "measured_at",
    "source_ref",
    "label_kind",
    "value",
    "lower",
    "upper",
)
DESIGN_ID_FIELDS = (*CASE_FIELDS, "family_id", "parent_id")
LOCKED_ENZYME_ENDPOINT = ("enzyme_residual_activity_after_alkali", "percent")
PRE_TRAINING = "pre_training"
POST_FREEZE_PROSPECTIVE = "post_freeze_prospective"
INPUT_RECEIPT = "prediction_input_receipt.json"
CHAIN_FIELDS = ("construct_id", "sequence_sha256", "sequence", "chain_role", "copy_number")
ENCODER_FIELDS = ("repo_id", "revision", "weights_sha256", "pooling", "long_chain_protocol")
PREDICTION_CASE_FIELDS = (
    *CASE_FIELDS,
    "construct_id",
    *(f"exposure_{key}" for key in EXPOSURE_FIELDS),
    "denominator",
    "exposure_metadata_json",
    "readout_protocol_json",
)
OUTCOME_COLUMNS = {
    "outcome_status",
    "measured_at",
    "label_kind",
    "value",
    "lower",
    "upper",
    "qualitative_outcome",
    "pre",
    "post",
    "measurement_json",
}


def digest(path):
    with path.open("rb") as handle:
        return file_digest(handle, "sha256").hexdigest()


def checked_bytes(path, fingerprint):
    contents = path.read_bytes()
    require(sha256(contents).hexdigest() == fingerprint, f"{path.name} changed after audit")
    return contents


def timestamp(value, field):
    time = datetime.fromisoformat(value)
    require(time.utcoffset() is not None, f"{field}: timezone required")
    require(time <= datetime.now(UTC), f"{field}: timestamp is in the future")
    return time


def read_rows(name, contents, required_fields, *, blinded=False):
    with StringIO(contents.decode("utf-8-sig"), newline="") as handle:
        reader = csv.DictReader(handle)
        fields = reader.fieldnames or []
        require(
            len(fields) == len(set(fields)) and set(required_fields) <= set(fields),
            f"{name}: missing or repeated columns",
        )
        if blinded:
            require(
                not OUTCOME_COLUMNS.intersection(fields),
                f"{name}: post-freeze registration requires outcome-blinded columns",
            )
        rows = list(reader)
        require(
            all(None not in row and None not in row.values() for row in rows),
            f"{name}: row does not match its columns",
        )
    return rows


def by_case(rows, name):
    keyed = {row["case_id"]: row for row in rows}
    require(
        len(keyed) == len(rows) and all(key.strip() for key in keyed),
        f"{name}: duplicate or blank case ID",
    )
    return keyed


def registration_chronology(record):
    mode = record.get("reservation_mode", PRE_TRAINING)
    require(mode in (PRE_TRAINING, POST_FREEZE_PROSPECTIVE), "Unknown reservation mode")
    reserved_at = timestamp(record["reserved_at"], "reserved_at")
    frozen_at = timestamp(record["model_frozen_at"], "model_frozen_at")
    prediction_at = timestamp(record["prediction_registered_at"], "prediction_registered_at")
    if mode == PRE_TRAINING:
        first_label_use = timestamp(
            record["first_project_supervised_use_at"], "first_project_supervised_use_at"
        )
        require(
            reserved_at < first_label_use <= frozen_at <= prediction_at,
            "Invalid reservation/model/prediction chronology",
        )
    else:
        require(
            frozen_at < reserved_at < prediction_at,
            "Post-freeze chronology requires model freeze, then reservation, "
            "then prediction receipt",
        )
        if "first_project_supervised_use_at" in record:
            first_label_use = timestamp(
                record["first_project_supervised_use_at"], "first_project_supervised_use_at"
            )
            require(first_label_use <= frozen_at, "Development supervision followed model freeze")
    return mode, prediction_at


def check_model_registration(record, mode, model_artifact):
    expected = record["model_sha256"]
    require(SHA256.fullmatch(expected), "Missing frozen model hash")
    if model_artifact is None:
        require(mode == PRE_TRAINING, "Post-freeze registration requires the locked model artifact")
        return None
    if mode == PRE_TRAINING:
        require(digest(model_artifact) == expected, "Frozen model file does not match registration")
        return None
    model_bytes = model_artifact.read_bytes()
    require(
        sha256(model_bytes).hexdigest() == expected, "Frozen model file does not match registration"
    )
    model = json.loads(model_bytes)
    lock_path = model_artifact.with_name("lock_manifest.json")
    require(lock_path.is_file(), "Post-freeze registration requires the model's lock_manifest.json")
    lock_bytes = lock_path.read_bytes()
    lock = json.loads(lock_bytes)
    require(
        model.get("development_manifest_sha256")
        == lock.get("development_manifest_sha256")
        == record["development_manifest_sha256"]
        and lock.get("models", {}).get(model.get("model"), {}).get("model_sha256") == expected,
        "Locked model and registration must match the same frozen development snapshot",
    )
    return sha256(lock_bytes).hexdigest()


def check_prediction_inputs(plan, record, cohort, model_artifact, lock_hash):
    receipt_hash = record.get("prediction_input_receipt_sha256")
    if receipt_hash is None:
        return {}
    require(lock_hash is not None, "An input receipt requires a post-freeze model lock")
    receipt = json.loads(checked_bytes(plan / INPUT_RECEIPT, receipt_hash))
    require(
        receipt.get("schema_version") == 1
        and receipt.get("model_sha256") == record["model_sha256"]
        and receipt.get("model_lock_manifest_sha256") == lock_hash
        and receipt.get("prediction_sha256") == record["prediction_sha256"],
        "Prediction input receipt does not bind the registered model and predictions",
    )
    checked = {
        INPUT_RECEIPT: receipt_hash,
        "cases.csv": receipt.get("cases_sha256"),
        "chains.csv": receipt.get("chains_sha256"),
    }
    model = json.loads(checked_bytes(model_artifact, record["model_sha256"]))
    embedding = receipt.get("embedding")
    if model.get("model") == "M3_35M":
        require(isinstance(embedding, dict), "35M input receipt requires the embedding files")
        name = embedding.get("filename")
        require(
            isinstance(name, str) and Path(name).name == name and Path(name).suffix == ".npz",
            "Invalid embedding filename in input receipt",
        )
        metadata_name = name + ".json"
        require(digest(plan / name) == embedding.get("sha256"), "Embedding input hash mismatch")
        metadata = json.loads(checked_bytes(plan / metadata_name, embedding.get("metadata_sha256")))
        require(metadata.get("npz_sha256") == embedding["sha256"], "Embedding metadata mismatch")
        require(
            set(ENCODER_FIELDS) <= metadata.keys()
            and {field: metadata[field] for field in ENCODER_FIELDS} == model.get("encoder"),
            "Embedding input encoder differs from the locked model",
        )
        checked[name] = embedding["sha256"]
        checked[metadata_name] = embedding["metadata_sha256"]
    else:
        require(embedding is None, "Unexpected embedding for a condition-only model")

    cases = by_case(
        read_rows(
            "cases.csv",
            checked_bytes(plan / "cases.csv", checked["cases.csv"]),
            PREDICTION_CASE_FIELDS,
            blinded=True,
        ),
        "prediction input cases",
    )
    require(cases.keys() == cohort.keys(), "Prediction inputs must cover the registered cases")
    chains = defaultdict(list)
    selected = {case["construct_id"] for case in cases.values()}
    for chain in read_rows(
        "chains.csv",
        checked_bytes(plan / "chains.csv", checked["chains.csv"]),
        CHAIN_FIELDS,
        blinded=True,
    ):
        construct = chain["construct_id"]
        if construct in selected:
            fingerprint = chain["sequence_sha256"]
            require(
                chain["sequence"]
                and sha256(chain["sequence"].encode("ascii")).hexdigest() == fingerprint,
                f"{construct}: prediction input sequence checksum mismatch",
            )
            chains[construct].append(fingerprint)
    for key, row in cases.items():
        expected = cohort[key]
        require(
            all(row[field] == expected[field] for field in CASE_FIELDS),
            f"{key}: prediction input condition, task, or unit differs from the cohort",
        )
        require(
            sorted(chains[row["construct_id"]]) == sorted(expected["sequence_sha256"].split(";")),
            f"{key}: prediction input chain hashes differ from the cohort",
        )
    return checked


def check_cohort(cohort, tables):
    seen_families = {row["family_id"].casefold() for row in tables["observations"]}
    seen_parents = {row["parent_id"].casefold() for row in tables["observations"]}
    seen_chains = {row["sequence_sha256"] for row in tables["chains"]}
    parents = defaultdict(set)
    family_names = {}
    family_by_parent = {}
    family_by_chain = {}
    for case_id, case in cohort.items():
        family = case["family_id"]
        parent = case["parent_id"].casefold()
        require(
            all(case[field] and case[field] == case[field].strip() for field in DESIGN_ID_FIELDS),
            f"{case_id}: incomplete design",
        )
        family_key = family.casefold()
        require(
            family_key not in seen_families,
            f"{case_id}: family appears in labeled development data",
        )
        require(
            parent not in seen_parents, f"{case_id}: parent appears in labeled development data"
        )
        require(
            family_names.setdefault(family_key, family) == family,
            f"{case_id}: inconsistent test family spelling",
        )
        require(case["family_evidence"].strip(), f"{case_id}: missing family evidence")
        chain_hashes = case["sequence_sha256"].split(";")
        require(
            all(SHA256.fullmatch(key) for key in chain_hashes),
            f"{case_id}: missing sequence identity",
        )
        require(
            not set(chain_hashes) & seen_chains,
            f"{case_id}: exact chain appears in development data",
        )
        require(
            family_by_parent.setdefault(parent, family) == family,
            f"{case_id}: parent shared across test families",
        )
        for chain_hash in chain_hashes:
            require(
                family_by_chain.setdefault(chain_hash, family) == family,
                f"{case_id}: exact chain shared across test families",
            )
        parents[family].add(parent)
    require(
        len(parents) >= 3,
        "The planned external evaluation requires at least three separate families",
    )
    return {family: len(items) for family, items in sorted(parents.items())}


def check_results(contents, cohort, prediction_at):
    results = by_case(read_rows("results.csv", contents, RESULT_FIELDS), "measurement file")
    require(set(results) <= set(cohort), "Result cases must have pre-registered IDs")
    outcome_types = defaultdict(int)
    measured_by_family = defaultdict(int)
    quantitative_by_family = defaultdict(int)
    for case_id, row in results.items():
        case = cohort[case_id]
        require(
            all(row[field] == case[field] for field in CASE_FIELDS),
            f"{case_id}: condition, task, or unit changed after registration",
        )
        require(row["source_ref"].strip(), f"{case_id}: missing outcome provenance")
        status = row["outcome_status"]
        require(
            status in {"measured", "failed", "not_measured"}, f"{case_id}: invalid outcome status"
        )
        outcome_types[status] += 1
        kind = row["label_kind"]
        fields = {field for field in ("value", "lower", "upper") if row[field]}
        qualitative = row.get("qualitative_outcome", "").strip()
        if status == "measured" or row["measured_at"]:
            require(
                timestamp(row["measured_at"], "measured_at") > prediction_at,
                f"{case_id}: outcome preceded the prediction receipt",
            )
        if status == "measured":
            require(
                kind in LABEL_FIELDS and fields == LABEL_FIELDS[kind],
                f"{case_id}: inconsistent label",
            )
            require(
                all(math.isfinite(float(row[field])) for field in fields),
                f"{case_id}: invalid label",
            )
            if kind == "interval":
                require(float(row["lower"]) <= float(row["upper"]), f"{case_id}: inverted interval")
            if kind == "qualitative":
                require(qualitative, f"{case_id}: missing qualitative outcome")
            else:
                require(
                    not qualitative, f"{case_id}: numeric label also carries a qualitative outcome"
                )
                quantitative_by_family[case["family_id"]] += 1
            measured_by_family[case["family_id"]] += 1
        else:
            require(
                not fields and not kind and not qualitative,
                f"{case_id}: non-measurement must not carry a label",
            )
    return {
        "outcomes": dict(outcome_types),
        "cases_without_outcomes": len(cohort) - len(results),
        "measured_rows_by_family": dict(sorted(measured_by_family.items())),
        "quantitative_rows_by_family": dict(sorted(quantitative_by_family.items())),
    }


def audit(snapshot, plan_dir=None, model_artifact=None):
    manifest_path = snapshot / "manifest.json"
    manifest_hash = digest(manifest_path)
    tables = verify(snapshot)
    require(
        digest(manifest_path) == manifest_hash, "Development manifest changed during verification"
    )
    report = {
        "development_manifest_sha256": manifest_hash,
        "development_rows": len(tables["observations"]),
        "scope": "Prospective input audit. Retrospective releases stay in development.",
        "verified_blind_labels_in_snapshot": 0,
        "status": "prospective_records_missing",
    }
    if plan_dir is None:
        return report

    registration = (plan_dir / "registration.json").read_bytes()
    registration_hash = sha256(registration).hexdigest()
    record = json.loads(registration)
    require(
        record["development_manifest_sha256"] == report["development_manifest_sha256"],
        "Registration refers to a different development snapshot",
    )
    mode, prediction_at = registration_chronology(record)
    if mode == POST_FREEZE_PROSPECTIVE:
        require(
            "results_sha256" not in record,
            "Post-freeze outcomes require a separate result manifest",
        )
    required_artifacts = {
        "cohort.csv": record["cohort_sha256"],
        "predictions.csv": record["prediction_sha256"],
    }
    result_manifest_path = plan_dir / "results_manifest.json"
    result_hash = record.get("results_sha256")
    if result_manifest_path.is_file():
        contents = result_manifest_path.read_bytes()
        result_manifest = json.loads(contents)
        require(not result_hash, "Declare the results hash once, in the separate result manifest")
        require(
            result_manifest["registration_sha256"] == registration_hash,
            "Results manifest does not bind to this registration",
        )
        result_hash = result_manifest["results_sha256"]
        require(SHA256.fullmatch(result_hash), "Invalid results SHA-256")
        report["results_manifest_sha256"] = sha256(contents).hexdigest()
    if result_hash:
        required_artifacts["results.csv"] = result_hash
    require(
        (plan_dir / "results.csv").is_file() == ("results.csv" in required_artifacts),
        "Results file and its declared SHA-256 must appear together",
    )
    checked_files = {}
    for name, expected in required_artifacts.items():
        contents = (plan_dir / name).read_bytes()
        require(
            sha256(contents).hexdigest() == expected, f"{name}: hash does not match declaration"
        )
        checked_files[name] = contents

    lock_hash = check_model_registration(record, mode, model_artifact)
    report["reservation_mode"] = mode
    if lock_hash is not None:
        report["model_lock_manifest_sha256"] = lock_hash
    require(
        record["reservation_reference"].strip() and record["prediction_receipt_reference"].strip(),
        "Missing reservation or prediction receipt provenance",
    )
    require(
        record["homology_review_reference"].strip(), "Missing review of non-identical relatives"
    )

    blinded = mode == POST_FREEZE_PROSPECTIVE
    cohort = by_case(
        read_rows("cohort.csv", checked_files["cohort.csv"], COHORT_FIELDS, blinded=blinded),
        "cohort",
    )
    report["parents_per_external_family"] = check_cohort(cohort, tables)
    predictions = by_case(
        read_rows(
            "predictions.csv",
            checked_files["predictions.csv"],
            (*CASE_FIELDS, "prediction"),
            blinded=blinded,
        ),
        "prediction file",
    )
    require(set(predictions) == set(cohort), "Predictions must cover the registered cases")
    for case_id, prediction in predictions.items():
        case = cohort[case_id]
        require(
            all(prediction[field] == case[field] for field in CASE_FIELDS),
            f"{case_id}: wrong condition, task, or unit",
        )
        require(math.isfinite(float(prediction["prediction"])), f"{case_id}: non-finite prediction")
    input_files = check_prediction_inputs(plan_dir, record, cohort, model_artifact, lock_hash)
    report["prediction_input_binding_status"] = "verified" if input_files else "unverified_legacy"
    report["registered_cases"] = len(cohort)
    report["registration_file_sha256"] = registration_hash
    report["checked_file_sha256"] = {**required_artifacts, **input_files}
    report["declared_model_sha256"] = record["model_sha256"]
    report["checkpoint_bytes_match_declared_hash"] = model_artifact is not None
    report["status"] = "prediction_files_consistent_measurements_missing"
    if "results.csv" in checked_files:
        report.update(check_results(checked_files["results.csv"], cohort, prediction_at))
        if report["cases_without_outcomes"]:
            report["status"] = "consistency_checks_passed_with_pending_outcomes"
        elif report["measured_rows_by_family"]:
            report["status"] = "consistency_checks_passed"
        else:
            report["status"] = "outcomes_consistent_no_measurements"
    report["attestations"] = (
        "The bound receipt verifies recorded inputs and prediction files. Actual assay material, "
        "conditions, denominator, chronology and independent families require source review."
    )
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("snapshot", type=Path)
    parser.add_argument("report", type=Path)
    parser.add_argument("--plan-dir", type=Path)
    parser.add_argument(
        "--model-artifact",
        type=Path,
        help="Check local frozen model bytes against the declared hash",
    )
    args = parser.parse_args()
    if args.model_artifact is not None and args.plan_dir is None:
        parser.error("--model-artifact requires --plan-dir")
    args.report.parent.mkdir(parents=True, exist_ok=True)
    result = audit(args.snapshot, args.plan_dir, args.model_artifact)
    args.report.write_text(
        json.dumps(result, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
    )
    print(result["status"])
