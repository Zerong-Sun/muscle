"""Synthetic alignment and weighting tests plus an optional archived-data regression."""

from importlib import import_module
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]


@pytest.fixture
def audit(monkeypatch):
    monkeypatch.syspath_prepend(str(ROOT / "datasets/alkaliprotein"))
    return import_module("audit_matched_modalities")


def _cases(audit):
    label = dict(
        task_id=audit.ENZYME,
        domain="enzyme",
        unit="percent",
        study_id="s",
        construct_id="c",
        family_id="f",
        label_kind="point",
        group_id="g",
        fold_id="fold",
        value=2.0,
    )
    rows = [
        dict(
            label,
            protocol=audit.STRICT,
            observation_id="obs",
            model=m,
            cohort=c,
            lower="2",
            upper="2",
            prediction="5",
        )
        for c in (audit.SEQUENCE, audit.STRUCTURE)
        for m in ["M1", "M2_sequence_only", "M2", "M3"]
        + (["M7", "M8"] if c == audit.STRUCTURE else [])
    ]
    return rows, {"obs": label}


def test_complete_cohort_required(audit):
    rows, labels = _cases(audit)
    assert audit._errors(rows, labels, labels.keys())[audit.STRUCTURE]["M8"] == {"obs": 3}
    with pytest.raises(ValueError, match="Duplicate"):
        audit._errors(rows + rows[:1], labels, labels.keys())
    with pytest.raises(ValueError, match="Different test"):
        audit._errors(rows[:-1], labels, labels.keys())
    with pytest.raises(ValueError, match="Different test"):
        audit._errors(rows, labels, set())


@pytest.mark.parametrize(
    "edits, error",
    [
        ({"fold_id": "other"}, "misassigned"),
        ({"group_id": "other"}, "identity"),
        ({"upper": "3"}, "label"),
        ({"prediction": "nan"}, "Nonfinite"),
    ],
)
def test_cross_modality_alignment(audit, edits, error):
    rows, labels = _cases(audit)
    rows[-1].update(edits)
    with pytest.raises(ValueError, match=error):
        audit._errors(rows, labels, labels.keys())


def test_group_pairing_uses_matched_backbone_and_equal_group_weights(audit):
    labels = {i: dict(study_id=i, group_id=i // 2) for i in range(3)}
    models = {
        "conditions": {0: 5, 1: 5, 2: 5},
        "esm35m": {0: 2, 1: 2, 2: 2},
        "esm35m_geometry": {0: 0, 1: 2, 2: 7},
    }
    summary = audit._summary(models, labels)
    assert summary["study_macro_mae_pp"]["esm35m_geometry"] == 3
    assert summary["group_macro_mae_pp"]["esm35m_geometry"] == 4
    assert summary["paired"]["esm35m_geometry"] == dict(
        reference="esm35m",
        group_delta_pp=2,
        groups_improved=1,
        groups_tied=0,
        groups=2,
        omit_one_group_delta_range_pp=[-1, 5],
    )


def test_reject_duplicate_sources(audit):
    with pytest.raises(ValueError, match="duplicate"):
        audit._unique([{"construct_id": "same"}] * 2, "construct_id")


def test_training_coverage_cannot_be_copied_across_cohorts(audit):
    labels = {i: dict(fold_id=str(i), group_id=i, study_id=i) for i in range(4)}
    matched = {i: labels[i] for i in range(3)}
    folds = []
    for cohort, members in [(audit.SEQUENCE, labels), (audit.STRUCTURE, matched)]:
        for i in labels:
            held = int(i in members)
            train = len(members) - held
            folds.append(
                dict(
                    protocol=audit.STRICT,
                    task_id=audit.ENZYME,
                    cohort=cohort,
                    fold_id=str(i),
                    held_out=i,
                    train_groups=train,
                    train_studies=train,
                    train_coverage=[train, 3],
                    held_coverage=[held, 1],
                    status="scored" if held else "held_rows_uncovered",
                )
            )
    audit._check_folds(folds, labels, matched)
    folds[4]["train_coverage"] = folds[0]["train_coverage"]
    with pytest.raises(ValueError, match="training"):
        audit._check_folds(folds, labels, matched)


def test_slice_uses_only_requested_full_predictions(audit):
    labels = {1: dict(study_id=1, group_id=1)}
    models = {"conditions": {0: 19, 1: 1}, "esm35m": {0: 0, 1: 2}}
    report = audit._slice_summary(models, labels)
    assert report["study_macro_mae_pp"] == {"conditions": 1, "esm35m": 2}
    assert report["paired"]["esm35m"]["group_delta_pp"] == 1
    assert report["paired"]["esm35m"]["omit_one_group_delta_range_pp"] is None


def test_reject_modified_archive(audit, tmp_path):
    table = tmp_path / "rows.csv"
    table.write_text("x\n0\n")
    expected = audit._hash(table)
    table.write_text("x\n1\n")
    with pytest.raises(ValueError, match="Checksum"):
        list(audit._rows(table, expected))


def test_local_snapshot_when_available(audit):
    outputs = ROOT / "outputs"
    pilot = outputs / "alkali-mac-training/structure-qc/formal-pilot"
    if not (pilot / "comparison-esm2-35m/development_predictions.csv").is_file():
        pytest.skip("Local archived predictions unavailable")
    report = audit.run_audit(outputs)
    coverage = report["coverage"]
    assert coverage["full"]["rows"] == 62
    assert coverage["fallback_rows"] == 21
    assert coverage["missing"] == dict(
        study_id=3, construct_id=8, group_id=2, rows=21, label_kinds={"interval": 14, "point": 7}
    )
    assert report["missing"]["study_macro_mae_pp"] == pytest.approx(
        dict(
            conditions=39.59142445,
            sequence_only=48.16495644,
            conditions_sequence=40.45031216,
            esm35m=36.91976056,
            esm150m=36.81540363,
        )
    )
    assert report["missing"]["paired"]["esm35m"]["groups_improved"] == 2
    assert report["full_on_matched"]["study_macro_mae_pp"]["conditions"] == pytest.approx(22.966279)
    assert coverage["matched"] == dict(
        study_id=5,
        construct_id=15,
        group_id=4,
        rows=41,
        label_kinds={"right_censored": 1, "interval": 35, "point": 5},
    )
    assert coverage["structure_rows"] == {"experimental": 18, "af2_public_seed_msa": 23}
    assert coverage["structure_constructs"] == {"experimental": 7, "af2_public_seed_msa": 8}
    assert report["full"]["study_macro_mae_pp"]["sequence_only"] == pytest.approx(40.9502394)
    mae = report["matched"]["study_macro_mae_pp"]
    assert mae["conditions"] == pytest.approx(15.19666527)
    assert mae["esm35m_geometry"] == pytest.approx(33.6063099)
    assert mae["esm150m_geometry"] == pytest.approx(32.6397270)
    paired = report["matched"]["paired"]["esm35m_geometry"]
    assert paired["groups_improved"] == 1
    assert paired["group_delta_pp"] == pytest.approx(18.42636664)
    assert paired["omit_one_group_delta_range_pp"] == pytest.approx([15.225904, 24.797928])
    assert report["fallback"]["study_macro_mae_pp"]["esm35m_geometry"] == pytest.approx(36.332152)
