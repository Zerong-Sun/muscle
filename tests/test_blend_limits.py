"""Check retrospective, aggregate-only bounds without a numerical optimizer."""

import json
import math
from fractions import Fraction
from importlib import import_module
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]


@pytest.fixture
def audit(monkeypatch):
    monkeypatch.syspath_prepend(str(ROOT / "datasets/alkaliprotein"))
    return import_module("audit_blend_limits")


def test_monotone_ties_and_order(audit):
    intervals = [(0, 0), (4, 4)]
    weights = [Fraction(1, 4), Fraction(3, 4)]
    assert audit._monotone_min([1, 2], intervals, weights) == 0
    assert audit._monotone_min([2, 2], intervals, weights) == 1
    assert audit._monotone_min([2, 1], intervals, weights) == 1


def test_interval_censoring_and_true_zero(audit):
    intervals = [(2, math.inf), (-1, 0), (0, 4)]
    weights = [Fraction(1, 3)] * 3
    assert audit._monotone_min([1, 2, 3], intervals, weights) == Fraction(2, 3)
    assert audit._interval({"label_kind": "point", "value": "0"}) == (0, 0)
    assert audit._loss(120, (80, math.inf)) == 0


def test_global_certificate_differs_from_per_observation_floor(audit):
    columns = [[1, 1], [0, 4]]
    weights = [Fraction(1, 2)] * 2
    assert audit._convex_bounds(columns, [(0, 0), (0, 0)], weights) == (Fraction(1, 2), 1)


def test_inner_optimum_cannot_be_certified_as_a_vertex(audit):
    with pytest.raises(ValueError, match="not certified"):
        audit._convex_bounds([[0], [2]], [(1, 1)], [1])


def test_reject_duplicate_or_unscorable_heldout_assignment(audit):
    obs = {"o": {"construct_id": "a"}}
    slot = dict(
        observation_id="o",
        protocol="joint_strict",
        identity_threshold_pct="40",
        fold_id="f",
        group_id="g",
        partition="development",
        construct_id="a",
        assignment="test",
        scorable="true",
    )
    assert audit._heldout_groups([slot], obs, "40") == {"o": "g"}
    for bad in ([slot, slot], [dict(slot, scorable="false")], [dict(slot, construct_id="b")], []):
        with pytest.raises(ValueError):
            audit._heldout_groups(bad, obs, "40")


def test_predictions_reject_stale_metadata_and_repeated_rows(audit):
    obs = {
        "a": dict(
            construct_id="c",
            study_id="s",
            exposure_ph="10",
            exposure_duration_h="1",
            exposure_temperature_c="25",
            label_kind="right_censored",
            lower="80",
            upper="",
        )
    }
    row = dict(
        model="condition_baseline",
        observation_id="a",
        construct_id="c",
        study_id="s",
        group_id="g",
        pH="10",
        hours="1",
        temperature_c="25",
        lower="80",
        upper="inf",
        prediction="89",
        interval_error_pp="0",
    )
    for updates, reason in (
        ({"group_id": "h"}, "identity"),
        ({"hours": "2"}, "identity"),
        ({"upper": "100"}, "Interval"),
        ({"prediction": "40"}, "error"),
    ):
        with pytest.raises(ValueError, match=reason):
            audit._predictions([row | updates], obs, {"a": "g"})
    with pytest.raises(ValueError, match="duplicate"):
        audit._predictions([row, row], obs, {"a": "g"})
    with pytest.raises(ValueError, match="Incomplete"):
        audit._predictions([row], obs, {"a": "g"})


def test_sha256_failure(tmp_path, audit):
    root = tmp_path / "alkali-mac-training"
    report = root / "optimization-v2/rounds/report.json"
    report.parent.mkdir(parents=True)
    report.write_text(json.dumps({"frozen_views_sha256": "wrong"}))
    (root / "views").mkdir()
    (root / "views/views_manifest.json").write_text("{}")
    with pytest.raises(ValueError, match="SHA-256"):
        audit.run_audit(tmp_path)


def test_local_frozen_artifacts_if_available(audit):
    outputs = ROOT / "outputs"
    if not (outputs / "alkali-mac-training/optimization-v2/rounds/report.json").exists():
        pytest.skip("Local untracked round outputs unavailable")
    summary = audit.run_audit(outputs)
    assert summary["observations"] == 62
    assert summary["predictions_checked"] == 620
    assert summary["strict_groups"] == 5 and summary["studies"] == 7
    assert summary["diagnostic_only"] and summary["uses_heldout_labels"]
    assert summary["per_observation_convex_floor_pp"] == pytest.approx(26.264078)
    assert summary["global_convex_min_pp"] == pytest.approx(28.71617554)
    assert summary["best_monotone_min_pp"] == pytest.approx(112613 / 5600)
    assert summary["by_model"]["round_8"]["monotone_min_pp"] == pytest.approx(20.14517857)
    serialized = json.dumps(summary, allow_nan=False)
    assert str(ROOT) not in serialized and "observation_id" not in serialized
    assert "weights" not in serialized and "construct_id" not in serialized
