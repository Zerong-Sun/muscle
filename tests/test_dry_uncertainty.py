"""Bounds, weighting and attribution checks for the historical enzyme audit."""

import json
import math
from importlib import import_module
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]


@pytest.fixture
def audit(monkeypatch):
    monkeypatch.syspath_prepend(str(ROOT / "datasets/alkaliprotein"))
    return import_module("dry_uncertainty")


def test_strict_20_includes_neither_exact_boundary_nor_unbounded_pass(audit):
    point = {"label_kind": "point", "value": 30}
    interval = {"label_kind": "interval", "lower": 20, "upper": 40}
    right = {"label_kind": "right_censored", "lower": 40, "upper": None}
    bounds = [
        audit._bounds(10, point),
        audit._bounds(11, point),
        audit._bounds(20, interval),
        audit._bounds(30, interval),
        audit._bounds(30, right),
        audit._bounds(20, right),
    ]
    assert bounds == [(20, 20), (19, 19), (0, 20), (0, 10), (10, math.inf), (20, math.inf)]
    assert audit._threshold(bounds) == {"certain": 2, "uncertain": 2, "excluded": 2}
    with pytest.raises(ValueError):
        audit._bounds(0, dict(interval, upper=19))
    with pytest.raises(ValueError):
        audit._bounds(math.nan, point)


def test_nested_studies_use_their_actual_weights_in_cluster_resampling(audit):
    labels = {
        0: dict(study_id="a", group_id="x"),
        1: dict(study_id="a", group_id="x"),
        2: dict(study_id="b", group_id="x"),
        3: dict(study_id="c", group_id="y"),
    }
    losses = {
        "conditions": {k: (2, 2) for k in labels},
        "esm35": {k: (v, v) for k, v in enumerate([0, 0, 3, 3])},
    }
    results = audit._cluster_stats(labels, losses)
    assert results["pooled_pp"]["delta_pp"] == -0.5
    assert results["study_macro_pp"]["delta_pp"] == 0
    assert results["group_macro_pp"]["delta_pp"] == 0
    assert results["pooled_pp"]["all_group_draws"]["improved"] == 3
    assert results["study_macro_pp"]["all_group_draws"]["tied"] == 2
    assert results["study_macro_pp"]["omit_one_group"]["range_pp"] == [-0.5, 1]
    assert results["group_macro_pp"]["draw_percentiles_pp"] == [-1, 0, 1]
    labels[3]["study_id"] = "a"
    with pytest.raises(ValueError, match="spans"):
        audit._cluster_stats(labels, losses)


def test_independent_calibration_never_inferred_from_development_groups(audit):
    result = audit._calibration(5, 1, 0)
    assert result["finite_historical_groups"] == 4
    assert result["hypothetical_order_statistic"] == 6
    assert result["min_groups_if_finite"] == 9
    assert result["min_groups_with_observed_unbounded_count"] == 19
    assert audit._calibration(20, 1, 0)["radius_pp"] is None


def test_changed_view_is_rejected(audit, tmp_path):
    v = tmp_path / "alkali-mac-training/views"
    v.mkdir(parents=True)
    (v / "views_manifest.json").write_text("{}")
    with pytest.raises(ValueError, match="digest"):
        audit.run_audit(tmp_path)


@pytest.fixture
def archive(audit):
    if not (
        ROOT / "outputs/alkali-mac-training/diagnostics/ood/support_by_observation.csv"
    ).exists():
        pytest.skip("Historical OOD archive unavailable")
    pytest.importorskip("Bio")
    return ROOT / "outputs"


def test_bad_support_replay_is_rejected(audit, archive, monkeypatch):
    original = audit.status_for_folds

    def changed(*args):
        rows = original(*args)
        rows[0]["fold_training_rows"] += 1
        return rows

    monkeypatch.setattr(audit, "status_for_folds", changed)
    with pytest.raises(ValueError, match="Archived support"):
        audit.run_audit(archive)


def test_history_replay(audit, archive):
    result = audit.run_audit(archive)
    json.dumps(result, allow_nan=False)
    full = result["overall"]
    assert (full["rows"], full["studies"], full["groups"]) == (62, 7, 5)
    assert result["checks"]["predictions_per_archive"] == 124
    assert [v["rows"] for v in result["by_support"].values()] == [3, 36, 23]
    assert [v["rows"] for v in result["selective"].values()] == [3, 39, 62]
    assert result["selective"]["inside_or_exact"]["coverage"] == pytest.approx(39 / 62)
    assert full["models"]["esm35"]["study_macro_pp"] == pytest.approx(28.716175542)
    assert full["models"]["esm35"]["absolute_error_lt_20"] == dict(
        certain=23, uncertain=6, excluded=33
    )
    stats = result["group_uncertainty"]["group_macro_pp"]
    assert stats["delta_pp"] == pytest.approx(-0.866641949)
    assert stats["omit_one_group"]["improved"] == 5
    assert stats["all_group_draws"]["worse"] == 572
    assert stats["resamples"] == 5**5
    assert stats["draw_percentiles_pp"][0] < 0 < stats["draw_percentiles_pp"][2]
    assert result["missing_fields"]["readout_protocol.ph"] == 50
    assert result["missing_fields"]["exposure_metadata.buffer"] == 17
    assert result["calibration"]["prospective_blind_labels"] == 0
