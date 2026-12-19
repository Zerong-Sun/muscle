"""Isolation and replay tests for the December development diagnostics."""

import importlib.util
from pathlib import Path

import pytest

spec = importlib.util.spec_from_file_location("diagnose", Path(__file__).with_name("diagnose.py"))
diagnose = importlib.util.module_from_spec(spec)
spec.loader.exec_module(diagnose)


def test_disallow_other_splits():
    with pytest.raises(ValueError, match="development subset"):
        diagnose.thermal_check(None, [{"split": "test", "status": "development"}])


def test_scale_interval_and_equal_study_weight():
    lower_only = [("a", 1.0, 4.0, float("inf"))]
    assert diagnose.training_scale(lower_only) == 4.0
    assert diagnose.training_scale([("a", -1.0, 4.0, 5.0)]) == 0.0
    data = lower_only * 20 + [("b", 2.0, 2.0, 2.0)]
    assert diagnose.training_scale(data) == 1.0


def test_locked_development_replay():
    if (
        not diagnose.DATABASE.exists()
        or not (diagnose.bench.ROOT / "v4/raw/data/subsets/mutation_tm/train.parquet").exists()
    ):
        pytest.skip("local data not present")
    result = diagnose.analyze()
    quality = result["thermal"]
    assert quality["source_rows"] == 300
    assert sum(r["comparisons"] for r in quality["flagged"].values()) == 72
    assert quality["sensitivity"]["excluding_two_sources"]["all"]["comparisons"] == 887
    assert quality["sensitivity"]["original"]["in_fold_range"]["comparisons"] == 878
    assert result["activity"]["contributing_groups"] == 3
    assert result["activity"]["scaled_mae_pp"] == pytest.approx(28.6381, abs=1e-4)
    for split in ("design", "transition"):
        scores = result["binding"][split]
        assert scores["aux_N30_within_block_shuffle"]["draws"] == 200
        assert len(scores["high_ph_temperature_aux_N30"]["folds"]) == (
            2 if split == "design" else 4
        )
