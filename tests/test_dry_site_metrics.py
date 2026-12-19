"""Checks for archived-site ROC/AP summaries and antibody denominators."""

import json
from importlib import import_module
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]


@pytest.fixture
def audit(monkeypatch):
    monkeypatch.syspath_prepend(str(ROOT / "datasets/alkaliprotein"))
    return import_module("dry_site_metrics")


def test_tied_thresholds_are_evaluated_together(audit):
    x, y = [3, 2, 2, 1], [1, 0, 1, 0]
    m = audit._metrics(x, y, [1] * 4)
    assert m["auroc"] == 3.5 / 4
    assert m["average_precision"] == pytest.approx((1 + 2 / 3) / 2)
    assert audit._metrics(x[::-1], y[::-1], [1] * 4) == m
    flat = audit._metrics([0, 0, 0], [0, 1, 0], [2, 1, 1])
    assert flat == {"auroc": 0.5, "average_precision": 0.25}


def test_undefined_and_malformed_inputs(audit):
    assert audit._metrics([1], [0], [1]) == {"auroc": None, "average_precision": None}
    assert audit._metrics([1], [1], [1]) == {"auroc": None, "average_precision": 1}
    with pytest.raises(ValueError):
        audit._metrics([1], [0, 1], [1])
    with pytest.raises(ValueError):
        audit._metrics([float("nan")], [1], [1])
    with pytest.raises(ValueError):
        audit._metrics([1], [1], [0])


def test_group_macro_and_pool_have_different_denominators(audit):
    rows = [
        dict(group=g, positive=y, m1=s, baseline=0)
        for g, y, s in [
            ("a", 1, 2),
            ("a", 0, 1),
            ("b", 1, 0),
            ("b", 0, 1),
            ("b", 0, 2),
            ("c", 0, 1),
        ]
    ]
    m = audit._group_summary(rows)
    assert m["antibodies_represented"] == 3
    assert m["antibodies_without_reports"] == 1
    assert m["all"]["sites"] == 6
    assert m["reported_subset"]["sites"] == 5
    assert m["antibody_macro"]["m1"]["auroc"] == 0.5
    assert m["antibody_macro"]["m1"]["average_precision"] == pytest.approx((1 + 1 / 3) / 2)
    assert m["within_antibody_pair_weighted"]["m1"] == pytest.approx(1 / 3)
    assert m["antibody_balanced_pool"]["prevalence"] == pytest.approx((1 / 2 + 1 / 3) / 3)


def test_reject_changed_inputs_and_baseline(audit, tmp_path):
    f = tmp_path / "alkaliprotein" / audit.LU
    f.parent.mkdir(parents=True)
    f.write_text("changed")
    with pytest.raises(ValueError, match="archive"):
        audit.run_audit(tmp_path)
    panel = dict(sites=2, positives=1, baseline=dict(auroc=0.5))
    with pytest.raises(ValueError, match="AUROC"):
        audit._check(panel, "baseline", dict(sites=2, positives=1, pooled_auc=1.0), "pooled_auc")


def test_archived_panels_if_installed(audit):
    if not all((ROOT / "outputs/alkaliprotein" / name).exists() for name in audit.PINNED):
        pytest.skip("Local historical site tables unavailable")
    report = audit.run_audit(ROOT / "outputs")
    json.dumps(report, allow_nan=False)
    first, second = report["lu"]["deamidation"], report["lu"]["isomerization"]
    assert first["antibodies_represented"] == 130
    assert second["antibodies_represented"] == 131
    assert first["all"]["prevalence"] == 41 / 753
    assert second["all"]["prevalence"] == 7 / 1249
    assert first["all"]["m1"]["average_precision"] == pytest.approx(0.3018216030)
    assert second["all"]["m1"]["average_precision"] == pytest.approx(0.1207554738)
    assert first["antibody_macro"]["antibodies"] == 34
    assert second["antibody_macro"]["antibodies"] == 7
    assert report["delmar"]["antibody_macro"] is None
    assert report["delmar"]["all"]["m1"]["average_precision"] == pytest.approx(0.6150021218)
    assert report["delmar"]["validation_subset"]["m1"]["average_precision"] == pytest.approx(
        0.746130358
    )
