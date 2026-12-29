"""A1 identities, failure cases and regression checks against the archived runs."""

import csv
from pathlib import Path

import numpy as np
import pytest

from molecular_dynamics.database.frontier.a1.v1 import controls


def test_exact_well_laws_and_entry_conditioning():
    double, third, slow = [controls.exact(*case[1:]) for case in controls.models()]
    np.testing.assert_allclose(double.survival, 0.98 ** np.asarray(controls.LAGS))
    assert double.mfpt == pytest.approx(50.0)
    # A must first reach B. From B it reaches C with probability 1/4 at exit.
    assert third.mfpt == pytest.approx(4 * (1 / 0.03 + 1 / 0.08))
    # At entry, the fast mode contributes 20 times as much flux as the slow mode.
    first_exit = (0.998 * 0.005 + 0.002 * 0.1 + 20 * (0.002 * 0.005 + 0.998 * 0.1)) / 21
    assert slow.survival[0] == pytest.approx(1 - first_exit)
    assert slow.survival[0] != pytest.approx(slow.transitions[0, 0, 0])


def test_temporal_and_population_evidence_are_independent():
    rows = {(r["model"], r["control"]): r for r in controls.synthetic()}
    projection = rows["slow_projection", "memoryless"]
    assert projection["population_match"] and not projection["time_match"]
    assert projection["lag_1_worst_tv"] < 1e-12
    assert projection["lag_16_worst_tv"] > 0.25
    assert projection["survival_max_abs"] > 0.19
    uniform = rows["double_well", "uniform_weights"]
    assert uniform["population_tv"] == pytest.approx(0.3)
    assert not uniform["population_match"] and uniform["time_match"]
    omitted = rows["hidden_third", "omit_third"]
    assert omitted["population_tv"] == pytest.approx(1 / 13)
    assert omitted["time_match"] is None and omitted["predicted_mfpt_ticks"] is None


def test_unchanged_or_frozen_frames_do_not_satisfy_shuffle_control():
    x = np.array([[1], [1], [0], [0]], dtype=bool)
    assert not controls.contact_control(x, x)["shuffle_rejected"]
    assert not controls.contact_control(x, x[[0, 0, 0, 0]])["same_counts"]
    frozen = np.ones_like(x)
    assert not controls.contact_control(frozen, frozen)["repeat_rejected"]
    moved = controls.contact_control(x, x[[0, 2, 1, 3]])
    assert moved["same_counts"] and moved["shuffle_rejected"]
    assert moved["expected_shuffle_pct"] == pytest.approx(200 / 3)
    assert moved["repeat_first_occ_mae_pp"] == 50


def test_replay_against_independent_archive(tmp_path):
    assert controls.run(tmp_path) == {
        "synthetic_cases": 14,
        "synthetic_passed": 14,
        "replay_groups": 52,
        "replay_passed": 52,
        "passed": True,
    }
    with (tmp_path / "replicas.csv").open() as stream:
        assert len(list(csv.DictReader(stream))) == (125 + 2) * 2
    with (tmp_path / "replay.csv").open() as stream:
        rows = list(csv.DictReader(stream))
    path = Path(controls.__file__).parents[2] / "time_order" / "conditions.csv"
    with path.open() as stream:
        for got, ref in zip(rows[:-2], csv.DictReader(stream), strict=True):
            for key in ("domain", "temperature_K", "group", "pairs", "replicas", "frames"):
                assert got[key] == ref[key]
            for key in ("original_pct", "expected_shuffle_pct"):
                assert float(got[key]) == pytest.approx(float(ref[key]))
            assert float(got["shuffled_pct"]) == pytest.approx(float(ref["one_shuffle_pct"]))
    for row in rows[-2:]:
        assert row["domain"] == "Villin"
        assert row["evidence"] == "insufficient_n2"
        assert row["temperature_role"] == "initial_velocity"
        assert float(row["delta_pp_lo95"]) < float(row["delta_pp"]) < float(row["delta_pp_hi95"])
