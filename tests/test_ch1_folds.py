"""CH1 retrospective checks on toy panels and optionally the pinned archive."""

import json
from importlib import import_module
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]


@pytest.fixture
def audit(monkeypatch):
    monkeypatch.syspath_prepend(str(ROOT / "datasets/alkaliprotein"))
    return import_module("audit_ch1_folds")


def test_only_within_fold_pairs_and_fold_balanced_mae(audit):
    # Different prediction offsets deliberately reverse all six cross-fold orders.
    y, predictions = [1, 2, 3, 4, 4], [11, 12, 1, 1, 1]
    folds = ["a", "a", "b", "b", "b"]
    result = audit._summarize(y, predictions, folds, retention=True)
    assert (result["correct"], result["tied"], result["wrong"], result["total"]) == (1, 2, 0, 3)
    assert result["half_credit"] == pytest.approx(2 / 3)
    assert result["fold_macro_half_credit"] == 0.75
    assert result["mae_pp"] == pytest.approx((10 + 8 / 3) / 2)
    risk = audit._summarize(y, predictions, folds, retention=False)
    assert risk["wrong"] == 1
    assert risk["mae_pp"] is None


def test_no_contrast_and_nonfinite_values(audit):
    result = audit._summarize([1, 1, 2], [1, 1, 2], [0, 0, 1], retention=True)
    assert result["total"] == result["comparable_folds"] == 0
    assert result["half_credit"] is None and result["fold_macro_half_credit"] is None
    with pytest.raises(ValueError):
        audit._summarize([1, 2], [2, float("nan")], [1, 1], retention=True)


def test_partition_integrity(audit):
    keys = {"x", "y"}
    rows = [
        dict(
            protocol=audit.PROTOCOL,
            fold=i,
            measurement_id=k,
            partition="test" if k == i else "train",
        )
        for i in keys
        for k in keys
    ]
    assert audit._membership(rows, keys) == {"x": "x", "y": "y"}
    for invalid in (rows[:-1], rows + rows[:1], [dict(r, partition="test") for r in rows]):
        with pytest.raises(ValueError):
            audit._membership(invalid, keys)


def test_unexpected_release_is_rejected(audit, tmp_path):
    release = tmp_path / "alkaliprotein/release-v0.6.2"
    release.mkdir(parents=True)
    (release / "manifest.json").write_text("{}")
    with pytest.raises(ValueError, match="Unverified"):
        audit.run_audit(tmp_path)


def test_replay_if_installed(audit, monkeypatch):
    outputs = ROOT / "outputs"
    if not all(
        (outputs / p).is_file()
        for p in (
            "alkali-score-v0.1/data/train.csv",
            "alkaliprotein/release-v0.6.2/manifest.json",
            "alkali-score-v0.1/runs/benchmark/predictions.csv",
            "alkali-score-v0.1/runs/benchmark_35m/predictions.csv",
        )
    ):
        pytest.skip("Local history unavailable")
    report = audit.run_audit(outputs)
    assert report["identical_links"] == report["rows"] == 16
    assert report["within_fold_pairs"] == 18 and report["cross_fold_pairs_excluded"] == 102
    assert report["excluded_equal_outcomes"] == 0
    methods = report["methods"]
    assert all(m["total"] == 18 and m["comparable_folds"] == 5 for m in methods.values())
    assert methods["mean"]["tied"] == 18
    assert methods["chemistry_ridge"]["mae_pp"] == pytest.approx(14.3733412)
    assert methods["esm_35m"]["mae_pp"] == pytest.approx(17.1636280)
    assert [
        methods[k]["correct"]
        for k in ("chemistry_ridge", "esm_8m", "esm_35m", "simple_count", "max", "equal")
    ] == [14, 11, 12, 14, 5, 9]
    assert methods["simple_count"]["half_credit"] == pytest.approx(15 / 18)
    assert "sequence" not in json.dumps(report, allow_nan=False)
    original = audit.read_csv

    def mismatch(path):
        rows = original(path)
        if path.name == "train.csv":
            next(r for r in rows if r["scaffold_family"] == "synthetic_tpr")["sequence_sha256"] = ""
        return rows

    monkeypatch.setattr(audit, "read_csv", mismatch)
    invalid = audit.run_audit(outputs)
    assert invalid["identical_links"] == 15 and invalid["status"] == "identity_mismatch"
    assert "methods" not in invalid
