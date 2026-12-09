"""Regression checks for the two supported prospective registration chronologies."""

import csv
import json
from hashlib import sha256
from importlib import import_module
from pathlib import Path

import pytest


@pytest.fixture
def validator(monkeypatch):
    scripts = Path(__file__).resolve().parents[1] / "datasets/alkaliprotein"
    monkeypatch.syspath_prepend(str(scripts))
    return import_module("audit_prospective")


@pytest.fixture
def fresh_record():
    return {
        "reservation_mode": "post_freeze_prospective",
        "model_frozen_at": "2026-01-01T09:00:00+08:00",
        "reserved_at": "2026-01-03T12:00:00+08:00",
        "prediction_registered_at": "2026-01-04T12:00:00+08:00",
    }


def test_fresh_prospective_reservation_can_follow_model_lock(validator, fresh_record):
    mode, prediction = validator.registration_chronology(fresh_record)
    assert mode == "post_freeze_prospective"
    assert prediction.isoformat() == fresh_record["prediction_registered_at"]


@pytest.mark.parametrize(
    ("field", "value", "error"),
    [
        ("reserved_at", "2026-01-01T09:00:00+08:00", "Post-freeze chronology"),
        ("reserved_at", "2026-01-04T12:00:00+08:00", "Post-freeze chronology"),
        ("model_frozen_at", "2026-01-01T09:00:00", "timezone required"),
        (
            "first_project_supervised_use_at",
            "2026-01-02T05:00:00+08:00",
            "Development supervision followed",
        ),
        ("reservation_mode", "unknown", "Unknown reservation mode"),
    ],
)
def test_fresh_mode_rejects_invalid_order_and_modes(validator, fresh_record, field, value, error):
    with pytest.raises(ValueError, match=error):
        validator.registration_chronology({**fresh_record, field: value})


def test_unversioned_registration_still_uses_pre_training_chronology(validator, fresh_record):
    record = {
        **fresh_record,
        "reserved_at": "2025-12-28T00:00:00Z",
        "first_project_supervised_use_at": "2025-12-30T00:00:00Z",
    }
    record.pop("reservation_mode")
    mode, _ = validator.registration_chronology(record)
    assert mode == "pre_training"
    with pytest.raises(ValueError, match="Invalid reservation/model/prediction chronology"):
        validator.registration_chronology({**record, "reserved_at": fresh_record["reserved_at"]})


def test_fresh_model_requires_exact_bytes_in_same_snapshot_lock(validator, tmp_path):
    model = tmp_path / "M1.json"
    snapshot = "a" * 64
    model.write_text(json.dumps({"model": "M1", "development_manifest_sha256": snapshot}))
    model_hash = sha256(model.read_bytes()).hexdigest()
    record = {"development_manifest_sha256": snapshot, "model_sha256": model_hash}
    mode = "post_freeze_prospective"
    with pytest.raises(ValueError, match="requires the locked model artifact"):
        validator.check_model_registration(record, mode, None)
    with pytest.raises(ValueError, match="requires the model's lock_manifest.json"):
        validator.check_model_registration(record, mode, model)
    lock = tmp_path / "lock_manifest.json"
    lock_content = {
        "development_manifest_sha256": snapshot,
        "models": {"M1": {"model_sha256": model_hash}},
    }
    lock.write_text(json.dumps(lock_content))
    assert (
        validator.check_model_registration(record, mode, model)
        == sha256(lock.read_bytes()).hexdigest()
    )
    with pytest.raises(ValueError, match="same frozen development snapshot"):
        lock.write_text(json.dumps({**lock_content, "development_manifest_sha256": "b" * 64}))
        validator.check_model_registration(record, mode, model)
    with pytest.raises(ValueError, match="does not match registration"):
        validator.check_model_registration({**record, "model_sha256": "b" * 64}, mode, model)


def test_pre_training_model_artifact_remains_optional(validator):
    record = {"model_sha256": "a" * 64}
    assert validator.check_model_registration(record, "pre_training", None) is None


def test_prediction_receipt_rejects_same_case_substitution(
    validator, tmp_path, fresh_record, monkeypatch
):
    def csv_file(name, fields, rows):
        path = tmp_path / name
        with path.open("w", encoding="utf-8", newline="") as stream:
            table = csv.DictWriter(stream, fieldnames=fields, lineterminator="\n")
            table.writeheader()
            table.writerows(rows)
        return path

    def fingerprint(path):
        return sha256(path.read_bytes()).hexdigest()

    manifest = tmp_path / "manifest.json"
    manifest.write_text("{}")
    monkeypatch.setattr(validator, "verify", lambda _path: {"observations": [], "chains": []})
    snapshot = fingerprint(manifest)
    model = tmp_path / "M1.json"
    model.write_text(json.dumps({"model": "M1", "development_manifest_sha256": snapshot}))
    lock = tmp_path / "lock_manifest.json"
    lock.write_text(
        json.dumps(
            {
                "development_manifest_sha256": snapshot,
                "models": {"M1": {"model_sha256": fingerprint(model)}},
            }
        )
    )

    case_rows, chain_rows, cohort_rows = [], [], []
    for i, sequence in enumerate(("ACDE", "FGHI", "KLMN")):
        identity = {
            "case_id": f"case-{i}",
            "condition_id": f"condition-{i}",
            "task_id": "enzyme_residual_activity_after_alkali",
            "unit": "percent",
        }
        construct = f"construct-{i}"
        chain_hash = sha256(sequence.encode("ascii")).hexdigest()
        case_rows.append(
            {
                **identity,
                "construct_id": construct,
                "exposure_ph": 10,
                "exposure_temperature_c": 30,
                "exposure_duration_h": 1,
                "denominator": "same_construct_untreated",
            }
        )
        chain_rows.append(
            {
                "construct_id": construct,
                "sequence": sequence,
                "sequence_sha256": chain_hash,
                "chain_role": "assayed_enzyme",
                "copy_number": 1,
            }
        )
        cohort_rows.append(
            {
                **identity,
                "family_id": f"family-{i}",
                "parent_id": f"parent-{i}",
                "sequence_sha256": chain_hash,
                "family_evidence": f"fixture-family-{i}",
            }
        )
    cases = csv_file("cases.csv", validator.PREDICTION_CASE_FIELDS, case_rows)
    chains = csv_file("chains.csv", validator.CHAIN_FIELDS, chain_rows)
    cohort = csv_file("cohort.csv", validator.COHORT_FIELDS, cohort_rows)
    predictions = csv_file(
        "predictions.csv",
        (*validator.CASE_FIELDS, "prediction"),
        [
            {**{key: row[key] for key in validator.CASE_FIELDS}, "prediction": 80}
            for row in case_rows
        ],
    )
    receipt = tmp_path / validator.INPUT_RECEIPT
    receipt.write_text(
        json.dumps(
            {
                "schema_version": 1,
                "model_sha256": fingerprint(model),
                "model_lock_manifest_sha256": fingerprint(lock),
                "cases_sha256": fingerprint(cases),
                "chains_sha256": fingerprint(chains),
                "prediction_sha256": fingerprint(predictions),
            }
        )
    )
    record = {
        **fresh_record,
        "development_manifest_sha256": snapshot,
        "model_sha256": fingerprint(model),
        "cohort_sha256": fingerprint(cohort),
        "prediction_sha256": fingerprint(predictions),
        "prediction_input_receipt_sha256": fingerprint(receipt),
        "reservation_reference": "fixture registration",
        "prediction_receipt_reference": "fixture receipt",
        "homology_review_reference": "fixture homology review",
    }
    registration = tmp_path / "registration.json"
    registration.write_text(json.dumps(record))
    report = validator.audit(tmp_path, tmp_path, model)
    assert report["prediction_input_binding_status"] == "verified"
    assert report["checked_file_sha256"]["cases.csv"] == fingerprint(cases)

    original_cases = cases.read_bytes()
    cases.write_bytes(original_cases.replace(b",10,", b",12,", 1))
    with pytest.raises(ValueError, match="cases.csv changed after audit"):
        validator.audit(tmp_path, tmp_path, model)
    cases.write_bytes(original_cases)

    original_predictions = predictions.read_bytes()
    predictions.write_bytes(original_predictions.replace(b",80", b",99", 1))
    registration.write_text(json.dumps({**record, "prediction_sha256": fingerprint(predictions)}))
    with pytest.raises(ValueError, match="does not bind the registered model and predictions"):
        validator.audit(tmp_path, tmp_path, model)
    predictions.write_bytes(original_predictions)

    cohort_rows[0]["sequence_sha256"] = sha256(b"RRRR").hexdigest()
    csv_file("cohort.csv", validator.COHORT_FIELDS, cohort_rows)
    record["cohort_sha256"] = fingerprint(cohort)
    registration.write_text(json.dumps(record))
    with pytest.raises(ValueError, match="prediction input chain hashes differ from the cohort"):
        validator.audit(tmp_path, tmp_path, model)

    record.pop("prediction_input_receipt_sha256")
    registration.write_text(json.dumps(record))
    assert validator.audit(tmp_path, tmp_path, model)["prediction_input_binding_status"] == (
        "unverified_legacy"
    )


@pytest.mark.parametrize("kind", ["cohort.csv", "predictions.csv"])
def test_post_freeze_registration_requires_outcome_blind_inputs(validator, kind):
    with pytest.raises(ValueError, match="outcome-blinded columns"):
        validator.read_rows(kind, b"case_id,value\na,12\n", ("case_id",), blinded=True)


def test_outcome_timestamp_strictly_follows_registered_prediction(validator, fresh_record):
    _, prediction_time = validator.registration_chronology(fresh_record)
    case = {
        "case_id": "case-1",
        "condition_id": "condition-1",
        "task_id": "endpoint",
        "unit": "percent",
        "family_id": "family-1",
    }
    header = ",".join(validator.RESULT_FIELDS)
    row = "case-1,condition-1,endpoint,percent,measured,2026-01-04T04:00:00Z,ref,point,8,,"
    early = f"{header}\n{row}\n"
    with pytest.raises(ValueError, match="outcome preceded the prediction receipt"):
        validator.check_results(early.encode(), {"case-1": case}, prediction_time)
    later = early.replace("04:00:00Z", "04:00:01Z")
    report = validator.check_results(later.encode(), {"case-1": case}, prediction_time)
    assert report["quantitative_rows_by_family"] == {"family-1": 1}


@pytest.fixture
def prospective_cohort():
    cohort = {}
    for i in range(3):
        case_id = f"case-{i}"
        cohort[case_id] = {
            "case_id": case_id,
            "condition_id": "condition-1",
            "task_id": "endpoint",
            "unit": "percent",
            "family_id": f"family-{i}",
            "parent_id": f"parent-{i}",
            "family_evidence": f"fixture-family-{i}",
            "sequence_sha256": sha256(case_id.encode()).hexdigest(),
        }
    return cohort


def test_development_parent_cannot_enter_cohort_under_a_different_family(
    validator, prospective_cohort
):
    snapshot = {
        "observations": [{"family_id": "different-family", "parent_id": "PARENT-0"}],
        "chains": [],
    }
    with pytest.raises(ValueError, match="parent appears in labeled development data"):
        validator.check_cohort(prospective_cohort, snapshot)


def test_parent_cannot_span_prospective_families_by_case_alias(validator, prospective_cohort):
    prospective_cohort["case-1"]["parent_id"] = "PARENT-0"
    snapshot = {"observations": [], "chains": []}
    with pytest.raises(ValueError, match="parent shared across test families"):
        validator.check_cohort(prospective_cohort, snapshot)


def test_parent_case_aliases_within_family_count_as_one_parent(validator, prospective_cohort):
    prospective_cohort["case-repeat"] = dict(
        prospective_cohort["case-0"],
        case_id="case-repeat",
        condition_id="condition-2",
        parent_id="PARENT-0",
    )
    snapshot = {"observations": [], "chains": []}
    assert validator.check_cohort(prospective_cohort, snapshot)["family-0"] == 1
