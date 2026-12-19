"""Public retrospective cohort checks, using abstract observations."""

from importlib import import_module
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]


@pytest.fixture
def audit(monkeypatch):
    monkeypatch.syspath_prepend(str(ROOT / "datasets/alkaliprotein"))
    return import_module("audit_reviewed_endpoints")


@pytest.fixture
def panel(audit):
    label = dict.fromkeys(audit.IDENTITY, "test") | dict(
        label_kind="interval",
        lower="40",
        upper="60",
        unit="percent",
    )
    base = label | dict(
        protocol="holdout", observation_id="a", fold_id="f", group_id="g", cohort="matched"
    )
    preds = [
        base | {"model": m, "prediction": "10" if m == "conditions" else "90"}
        for m in sorted(audit.BASELINES)
    ]
    return (preds, {"a": label}, {("holdout", "a"): base}, {("test", "holdout"): audit.BASELINES})


def test_fixed_average_precedes_interval_loss(audit, panel):
    values = audit._pair(*panel)["holdout", "a"]
    metrics = audit._summarize(panel[1], {"a": values}, ["f"])["study_macro_interval_mae_pp"]
    assert metrics["conditions"] == metrics["esm35"] == 30
    assert metrics[audit.HALF] == 0


@pytest.mark.parametrize(
    "field,value",
    [
        ("group_id", "wrong"),
        ("fold_id", "wrong"),
        ("unit", "fraction"),
        ("lower", "0"),
        ("cohort", "other"),
        ("prediction", "nan"),
    ],
)
def test_misaligned_comparisons_fail(audit, panel, field, value):
    panel[0][0][field] = value
    with pytest.raises(ValueError):
        audit._pair(*panel)


def test_incomplete_or_duplicate_predictions_fail(audit, panel):
    preds, *metadata = panel
    with pytest.raises(ValueError, match="coverage"):
        audit._pair(preds[:-1], *metadata)
    with pytest.raises(ValueError, match="repeated prediction"):
        audit._pair(preds + preds[:1], *metadata)


def test_candidate_status_and_provenance(audit):
    observation = dict(
        observation_id="a",
        construct_id="c",
        redistribution="reviewed",
        candidate_status="direct_full_sequence_candidate",
        evidence_role="direct",
        duplicate_of="",
    )
    construct = dict(construct_id="c", sequence_status="verified_complete")
    tables = {"observations": [observation], "constructs": [construct]}
    assert list(audit._candidates(tables)) == ["a"]
    for change in (
        {"redistribution": "unresolved"},
        {"evidence_role": "conflict"},
        {"duplicate_of": "b"},
    ):
        with pytest.raises(ValueError):
            audit._candidates(tables | {"observations": [observation | change]})
    construct["sequence_status"] = "reference_only"
    with pytest.raises(ValueError):
        audit._candidates(tables)


def test_public_archive_if_available(audit):
    outputs = ROOT / "outputs"
    if not (
        outputs / "alkali-mac-training/ephod-training/endpoint-round-2-public/metrics.json"
    ).exists():
        pytest.skip("Local archive absent")
    report = audit.run_audit(outputs)
    checks = report["checks"]
    assert checks["predictions_checked"] == 1009
    assert checks["reviewed_candidates"] == 59
    assert checks["distinct_test_observations"] == 55
    assert checks["scored_joint_strict_folds"] == 0
    enzyme = report["performance"]["enzyme_residual_activity_after_alkali"]
    assert enzyme["leave_study_out"] == enzyme["leave_family_out"]
    assert enzyme["leave_study_out"]["observations"] == 28
    assert enzyme["leave_study_out"]["study_macro_interval_mae_pp"][audit.HALF] == pytest.approx(
        45.0188872
    )
