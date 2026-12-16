"""Regression tests for the condition and pair audit."""

import json
from importlib import import_module
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]


@pytest.fixture
def audit(monkeypatch):
    monkeypatch.syspath_prepend(str(ROOT / "datasets/alkaliprotein"))
    return import_module("audit_condition_preferences")


def obs(seq, value, ph=9, **updates):
    return {
        "study_id": "study",
        "parent_id": "parent",
        "task_id": "residual",
        "unit": "percent",
        "denominator": "same_construct_untreated",
        "readout_id": "method",
        "batch_id": f"batch{ph}",
        "exposure_id": f"exp{ph}",
        "exposure_ph": str(ph),
        "exposure_temperature_c": "25",
        "exposure_duration_h": "1",
        "exposure_alkali": "",
        "exposure_alkali_molar": "",
        "exposure_cycles": "",
        "exposure_metadata_json": "{}",
        "protocol_steps_json": "[]",
        "observation_id": f"{seq}{ph}",
        "construct_id": seq,
        "label_kind": "point",
        "value": str(value),
        **updates,
    }


SEQS = {"a": "hash1", "b": "hash2"}


def test_separation_is_not_reversal(audit):
    rows = [obs("a", 20), obs("b", 10), obs("a", 30, 10), obs("b", 10, 10)]
    result = audit.audit_task(rows, SEQS)
    assert result["exposure_ph"] == {"repeated": 1, "separated_gaps": 1, "reversals": 0}
    rows.extend([obs("a", 1, 11), obs("b", 20, 11)])
    assert audit.audit_task(rows[::-1], SEQS)["exposure_ph"]["reversals"] == 1
    rows[-1]["readout_id"] = "other"
    assert audit.audit_task(rows, SEQS)["exposure_ph"]["reversals"] == 0


def test_censoring_touches_interval_and_no_cross_batch(audit):
    rows = [
        obs("a", "", label_kind="interval", lower="5", upper="10"),
        obs("b", "", label_kind="right_censored", lower="10", upper=""),
        obs("b", 90, batch_id="other"),
    ]
    result = audit.audit_task(rows, SEQS)
    assert result["pair_condition_comparisons"] == 1
    assert result["strictly_ordered"] == 0
    rows[1]["lower"] = "11"
    assert audit.audit_task(rows, SEQS)["strictly_ordered"] == 1


@pytest.mark.parametrize("field", ["exposure_temperature_c", "exposure_metadata_json", "parent_id"])
def test_confounding_changes(audit, field):
    rows = [
        obs("a", 20),
        obs("b", 10),
        obs("a", 1, 10, **{field: "30"}),
        obs("b", 20, 10, **{field: "30"}),
    ]
    assert audit.audit_task(rows, SEQS)["exposure_ph"]["repeated"] == 0


def test_replicates_and_folds(audit):
    rows = [obs("a", 20), obs("b", 10)]
    with pytest.raises(ValueError, match="replicates"):
        audit.audit_task(rows, {"a": "x", "b": "x"})
    pred = {m: {"a9": 21, "b9": 10} for m in audit.MODELS}
    with pytest.raises(ValueError, match="holdout"):
        audit.audit_task(rows, SEQS, {"a9": "1", "b9": "2"}, pred)
    pred["condition_baseline"]["b9"] = 21
    result = audit.audit_task(rows, SEQS, {"a9": "1", "b9": "1"}, pred)
    assert result["condition_baseline"]["study_macro_concordance"] == 0.5
    assert result["esm35_baseline"]["study_macro_concordance"] == 1


def test_frozen_summary(audit):
    if not (ROOT / "outputs/alkali-mac-training/optimization-v2/rounds/report.json").exists():
        pytest.skip("Local frozen predictions unavailable")
    expected = json.loads((ROOT / "evaluations/2026-12-16/summary.json").read_text())
    assert audit.audit(ROOT / "outputs") == expected
