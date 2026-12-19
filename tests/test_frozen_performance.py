"""Regression tests use synthetic observations, with an optional local artifact check."""

import json
from importlib import import_module
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]


@pytest.fixture
def audit(monkeypatch):
    monkeypatch.syspath_prepend(str(ROOT / "datasets/alkaliprotein"))
    return import_module("audit_frozen_performance")


def _case(audit):
    row = dict.fromkeys(audit.IDENTITY, "example")
    row.update(
        protocol="test",
        fold_id="f",
        observation_id="o",
        group_id="g",
        model="conditions",
        lower="0",
        upper="5",
        prediction="7",
        label_kind="interval",
    )
    label = dict(row, lower=0, upper=5, value=None)
    return row, {("test", "f", "o"): label}


def test_zero_bounds_interval_and_censoring(audit):
    row, labels = _case(audit)
    label = next(iter(labels.values()))
    assert audit._distance(row, label) == 2
    assert audit._distance(dict(row, prediction="-1"), label) == 1
    assert audit._distance(dict(row, prediction="3"), label) == 0
    for r in (label, row):
        r["label_kind"] = "right_censored"
    assert audit._distance(dict(row, upper=""), dict(label, upper=None)) == 0


@pytest.mark.parametrize(
    "edits, error",
    [
        ({"study_id": "wrong"}, "identity"),
        ({"upper": "2"}, "label"),
        ({"prediction": "nan"}, "Nonfinite"),
        ({"fold_id": "bad"}, "eligible"),
    ],
)
def test_reject_bad_prediction(audit, edits, error):
    row, labels = _case(audit)
    with pytest.raises(ValueError, match=error):
        audit._validate([row | edits], labels)


def test_reject_duplicates_and_incomplete_comparison(audit):
    row, labels = _case(audit)
    with pytest.raises(ValueError, match="Duplicate"):
        audit._validate([row, row], labels)
    with pytest.raises(ValueError, match="Missing comparison"):
        audit._validate([row], labels)


def test_bootstrap_uses_groups_not_observation_counts(audit):
    labels = {
        i: dict(study_id=i // 2, group_id=i // 2, construct_id=i, label_kind="point")
        for i in range(3)
    }
    models = {"conditions": {0: 1, 1: 1, 2: 1}, "esm35": {0: 0, 1: 0, 2: 4}}
    assert audit._summary(models, labels)["study_macro_interval_mae_pp"]["esm35"] == 2
    paired = audit._paired(models, labels)
    assert paired["resamples"] == 4
    assert paired["delta_pp"] == 1
    assert paired["exact_bootstrap_95pct_pp"] == [-1, 3]


def test_strict_rejects_shared_source(audit):
    class SharedSource:
        def execute(self, _):
            for side in ("train", "test"):
                yield dict.fromkeys(audit.ISOLATION, side) | dict(
                    source_id="same", fold_id="fold", assignment=side, group_id=side
                )

    with pytest.raises(ValueError, match="overlapping"):
        audit._strict_isolation(SharedSource())


def test_hash_mismatch(audit, tmp_path):
    directory = tmp_path / "endpoint-round-2"
    directory.mkdir()
    (directory / "metrics.json").write_text(json.dumps({"heldout_predictions_sha256": "bad"}))
    (directory / "heldout_predictions.csv").write_text("mismatch")
    with pytest.raises(ValueError, match="SHA-256"):
        audit._verify_files(tmp_path)


def test_local_snapshot_when_available(audit):
    outputs = ROOT / "outputs"
    if not (outputs / "alkali-mac-training/ephod-training/data/training.sqlite").exists():
        pytest.skip("Local untracked training snapshot unavailable")
    report = audit.run_audit(outputs)
    assert report["checks"]["predictions_checked"] == 3077
    assert report["database"]["a_layer"]["observations"] == 118
    assert report["strict_paired"]["resamples"] == 3125
    assert report["strict_paired"]["exact_bootstrap_95pct_pp"] == pytest.approx(
        [-2.60305, 1.02558], abs=1e-5
    )
    strict = report["performance"][audit.ENZYME]["joint_strict"]
    assert strict["study_macro_interval_mae_pp"]["esm35"] == pytest.approx(28.71618, abs=1e-5)
    dbc = report["performance"]["column_dbc10"]["same_family_new_variant"]
    assert dbc["study_macro_interval_mae_pp"]["conditions"] == pytest.approx(13.5913, abs=1e-4)
