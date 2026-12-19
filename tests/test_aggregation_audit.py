"""Toy and optional archived-data regression tests for aggregate-only BLI evaluation."""

from importlib import import_module
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]


@pytest.fixture
def audit(monkeypatch):
    monkeypatch.syspath_prepend(str(ROOT / "datasets/alkaliprotein"))
    return import_module("audit_aggregation")


def test_rank_direction_numerical_tie_and_excluded_pairs(audit):
    x = [1, 2, 2 + 1e-14, 4]
    y = [10, 8, 7, 7]
    m = audit._metrics(x, y)
    assert (m["correct"], m["tied"], m["wrong"], m["total"]) == (4, 1, 0, 5)
    assert m["half_credit"] == pytest.approx(0.9)
    assert m["rho"] < 0
    assert audit._ranks(np.array([7, 5, 5, 1])).tolist() == [4, 2.5, 2.5, 1]


@pytest.mark.parametrize("values", [[3], [3, 3], []])
def test_no_contrast(audit, values):
    m = audit._metrics(values, values)
    assert m["rho"] is None and m["half_credit"] is None


@pytest.mark.parametrize("values", [[1], [1, float("nan")]])
def test_bad_values(audit, values):
    with pytest.raises(ValueError):
        audit._metrics(values, [2, 3])


def test_incomplete_not_zero(audit):
    methods = audit._fixed(np.array([[1, 2, np.nan, 0], [2, 3, 4, 0]]), [4, 1], [1, 0], [2, 4])
    assert methods["M3"] is None
    assert methods["M4"]["half_credit"] == 0.5
    assert methods["max"]["half_credit"] == 1
    for name in ["equal", "percentile", "without_M3", "other_panel"]:
        assert methods[name] is None


def test_outcome_reversal_does_not_change_training(audit):
    train = np.array([[0, 1, 3, 4], [2, 1, 0, 1], [4, 0, 2, 4], [1, 1, 0, 0]])
    y = np.array([4, 2, 1, 3])
    a = audit._grid_diagnostic(train, y, train[:3], y[:3])
    b = audit._grid_diagnostic(train, y, train[:3], -y[:3])
    assert a["correct"] == b["wrong"] == 3
    assert a["training_sensitivity"]["grid_count"] == 286
    for key in ("tied_best", "selection_changes", "train_half_credit", "deletions"):
        assert a["training_sensitivity"][key] == b["training_sensitivity"][key]
    with pytest.raises(ValueError):
        audit._grid_diagnostic(train, y * 0, train, y)


def test_manifest_guard(audit, tmp_path):
    release = tmp_path / "alkaliprotein/release-v0.6.2"
    release.mkdir(parents=True)
    (release / "manifest.json").write_text("{}")
    with pytest.raises(ValueError, match="Different release"):
        audit.run_audit(tmp_path)


def test_snapshot_replay_if_available(audit):
    if not (ROOT / "outputs/alkaliprotein/release-v0.6.2/manifest.json").is_file():
        pytest.skip("Public snapshot not installed")
    scenarios = audit.run_audit(ROOT / "outputs")["scenarios"]
    for p in scenarios["as_recorded"]["panels"].values():
        assert p["complete"] == p["covered"]["M2"] == p["covered"]["M4"] == 0
        assert p["methods"]["equal"] is None
    nominal = scenarios["nominal_ph_sensitivity"]
    a, b = nominal["panels"].values()
    assert [p["methods"]["equal"]["correct"] for p in (a, b)] == [51, 625]
    x, y = (p["methods"]["other_panel"] for p in (a, b))
    assert (x["correct"], x["tied"], x["wrong"]) == (37, 0, 81)
    assert (y["correct"], y["tied"], y["wrong"]) == (445, 62, 313)
    assert [p["training_sensitivity"]["selection_changes"] for p in (x, y)] == [18, 6]
    assert not any(d["beats_controls_on_both"] for d in nominal["summary"].values())
    assert nominal["summary"]["equal"]["macro"] == pytest.approx((51 / 118 + 625 / 820) / 2)
