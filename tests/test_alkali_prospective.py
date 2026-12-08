"""Regression checks for the two supported prospective registration chronologies."""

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
