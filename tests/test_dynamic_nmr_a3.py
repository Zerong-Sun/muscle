"""A3 real NMR holdout, anti-leak checks, bounds and an explicit failure example."""

import csv
import json
from pathlib import Path

import numpy as np
import pytest

from molecular_dynamics.database.frontier.a3.v1.nmr import diagnostics, freeze, score

RUN = freeze.HERE / "results/2026-12-29/run-01"


def test_temperature_holdout_rejects_leakage_and_incomplete_panel():
    dg = np.array([0.48, 0.71, 0.63, 0.4, 0.12])
    spread = np.array([0.1, 0.17, 0.13, 0.12, 0.29])
    before = freeze.make_predictions(dg, spread)
    for idx, original in enumerate(before):
        altered, widths = dg.copy(), spread.copy()
        altered[idx], widths[idx] = -0.1, 0.05
        new = freeze.make_predictions(altered, widths)[idx]
        assert original["prior_dG"] == new["prior_dG"]
        assert original["free_n"] == new["free_n"]
        assert original["guided_n"] != new["guided_n"]
    with pytest.raises(ValueError):
        freeze.make_predictions(dg[:4], spread[:4])
    with pytest.raises(ValueError):
        freeze.make_predictions(dg, np.zeros(5))


def test_no_access_to_any_1d_acquisition_while_generating(tmp_path, monkeypatch):
    system_open = Path.open

    def block(path, *args, **kwargs):
        if path == score.PEAKS:
            pytest.fail("Forecast read the 1D acquisition")
        return system_open(path, *args, **kwargs)

    monkeypatch.setattr(Path, "open", block)
    out = tmp_path / "state"
    receipt = freeze.freeze(out)
    rows, chosen = score.load_predictions(out, receipt)
    assert chosen == 288
    assert all(float(r["free"]) == float(r["reweighted"]) for r in rows)
    assert len({r["K"] for r in rows}) == 5
    with pytest.raises(FileExistsError):
        freeze.freeze(out)


def test_minimal_reweighting_and_forbidden_support_creation():
    assert freeze.project(128, 0.6, 0.8) == 0.6
    assert freeze.project(128, 0.2, 0.35) == 0.35
    assert freeze.project(128, 0.4, 0.8) == 0.5
    with pytest.raises(ValueError):
        freeze.project(0, 0.1, 0.9)
    with pytest.raises(ValueError):
        freeze.project(256, 0.1, 0.9)


def test_inconsistent_cycles_and_tight_joint_bounds():
    # Exact ratio 2, two different positive scale factors. Extremes are attained.
    lower = np.array([0.1, 0.5])
    upper = np.array([0.4, 0.7])
    points = np.array([[10, 40], [20, 80]])
    bounds = score.compatible(lower, upper, points, 0)
    np.testing.assert_allclose(bounds, [[0.25, 0.5], [0.35, 0.7]])
    # With overlapping individual intervals, two opposite ratios form a cycle.
    assert score.compatible(np.full(2, 0.1), np.full(2, 0.9), np.array([[1, 2], [2, 1]]), 0) is None
    with pytest.raises(ValueError):
        score.compatible(lower, upper, points, 10)


def test_wrong_receipt_foreign_protocol_and_tampering(tmp_path, monkeypatch):
    out = tmp_path / "q"
    receipt = freeze.freeze(out)
    with pytest.raises(ValueError, match="receipt"):
        score.score(out, "0" * 64)
    with monkeypatch.context() as mp:
        mp.setattr(score, "PROTOCOL", dict(freeze.PROTOCOL, pH=7.5))
        with pytest.raises(ValueError, match="protocol"):
            score.score(out, receipt)
    with monkeypatch.context() as mp:
        mp.setattr(score, "PEAKS", freeze.HSQC)
        with pytest.raises(ValueError, match="1D source"):
            score.score(out, receipt)
    (out / "predictions.csv").write_text("tamper")
    with pytest.raises(ValueError, match="forecast"):
        score.score(out, receipt)


def test_decisive_holdout_joint_infeasibility_and_real_corner():
    assert diagnostics.run(RUN, verify=True) == "stop"
    with (RUN / "summary.csv").open() as f:
        free, guided, reweighted, *_ = csv.DictReader(f)
    assert float(guided["hsqc_mae"]) < float(free["hsqc_mae"])
    assert float(guided["at_chosen_K_mae"]) > float(free["at_chosen_K_mae"])
    assert float(guided["profile_mae"]) < float(free["profile_mae"])
    assert reweighted["profile_mae"] == free["profile_mae"]
    report = json.loads((RUN / "decision.json").read_text())
    assert not report["valid_population"] and not report["valid_time"]
    assert report["worst_1px_corner_change"] > 0
    with (RUN / "witness.csv").open() as f:
        _, row, wide = csv.DictReader(f)
    assert float(row["necessary_radius"]) == pytest.approx(float(row["joint_required_px"]))
    assert 16.23 < float(row["necessary_radius"]) < 16.25
    assert float(wide["joint_required_px"]) > 2


def test_rebuild_without_retraining_on_verification(tmp_path, monkeypatch):
    out = tmp_path / "case"
    receipt = freeze.freeze(out)
    monkeypatch.setattr(freeze, "prior", lambda *a: pytest.fail("Evaluation refit the predictions"))
    score.score(out, receipt)
    assert diagnostics.run(out, verify=False) == "stop"
    assert diagnostics.run(out, verify=True) == "stop"
    (out / "corners.csv").write_text("changed")
    with pytest.raises(ValueError):
        diagnostics.run(out, verify=True)
