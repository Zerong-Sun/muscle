"""Replay the paired experiment and test the estimators using only NumPy and pytest."""

from itertools import product

import design
import numpy as np
import precision
import pytest
import score


def test_prefix_ranking_ties_and_replay():
    m = design.RADIUS * 0.65
    p = np.array([[0, m, 2 * m, 0], [m, 0, 0, 0], [m, 0, 0, 0], [0, 0, 0, 0]])
    w = design.select(p, 24, 1)
    assert w[1] == 1 and sorted(w) == [0, 0, 1, 3]
    np.testing.assert_array_equal(w, design.select(p, 24, 1))
    p[2, 3] = 3 * m
    assert design.select(p, 24, 1)[2] == 1
    p[0, 0] = np.nan
    with pytest.raises(ValueError):
        design.select(p, 24, 1)


def test_all_binary_quartets():
    h = np.asarray(list(product((0, 1), repeat=4)))
    chosen = np.zeros_like(h, dtype=bool)
    chosen[:, 0] = True
    weighted = (h[:, :1] + 3 * h[:, 1:]) / 4
    np.testing.assert_allclose(weighted.mean(1), h.mean(1))
    naive = (h[:, :1] + h[:, 1:]) / 2
    assert np.any(naive.mean(1) != h.mean(1))
    diag = precision.alternatives(h, chosen)
    np.testing.assert_allclose(diag["screen"], weighted.var(1))
    best = np.min(
        [((h[:, [i]] + 3 * np.delete(h, i, axis=1)) / 4).var(1) for i in range(4)], axis=0
    )
    np.testing.assert_allclose(diag["oracle"], best)


def test_water_weights_normalized_independently():
    values = np.array([[[[0.0], [0.0], [1.0], [0.0]], [[0.0], [1.0], [1.0], [0.0]]]])
    w = np.array([[[0, 0, 3, 1], [0, 1, 3, 0]]])
    np.testing.assert_allclose(score.block_mean(values, w / 4), [[0.875]])
    with pytest.raises(AssertionError):
        score.block_mean(values, w / 2)


def test_rigid_body_and_first_observed_crossing():
    z = np.load(design.RAW / "start.npz")["explicit"][score.ca_index()].astype(float)
    p = np.tile(z, (1, 10, 1, 1))
    p[0, 2] = z * 1.1
    rot = np.array([[0, -1, 0], [1, 0, 0], [0, 0, 1]])
    new = p @ rot + np.arange(10)[None, :, None, None]
    v = score.indicators(new, z)
    np.testing.assert_allclose(v, score.indicators(p, z), atol=1e-11)
    np.testing.assert_array_equal(v[0, :10], [0, 0] + [1] * 8)
    new[0, 5, 0] = np.nan
    with pytest.raises(ValueError):
        score.indicators(new, z)


def test_pair_checks_fail_independently():
    def empty():
        return dict(
            x=np.zeros((1, 1, 1, 10, 35, 3)),
            w=np.ones((1, 1, 1)),
            vals=np.zeros((1, 1, 1, 49)),
            vhash=np.array(["same"]),
            energy=0.0,
        )

    assert score.paired(empty(), empty())["passed"]
    for field, index, new in (
        ("x", (0, 0, 0, 5, 0, 0), 0.00011),
        ("vhash", 0, "X"),
        ("vals", (0, 0, 0, 9), 1),
    ):
        bad = empty()
        bad[field][index] = new
        assert not score.paired(empty(), bad)["passed"]
    assert not score.paired(empty(), dict(empty(), energy=0.0101))["passed"]


def test_gate_direction_and_field_max():
    z = np.zeros((48, 49))
    b = z.copy()
    b[:, 48] = 0.001
    g = score.gates(z, b, z, b)
    assert all(r["strict"] for r in g[:-1])
    assert g[-1]["absolute_pass"] and not g[-1]["noninferior"] and not g[-1]["strict"]


def test_audit_observed_data():
    score.verify()
    assert precision.diagnostics() == design.read(design.HERE / "precision.json")
    report = design.read(score.RESULT / "decision.json")
    assert (report["direct_hits"], report["corrected_hits"], report["reference_hits"]) == (
        83,
        81,
        261,
    )
    assert report["paired"]["velocity_mismatch"] == 1
    assert not report["acceptable"] and not report["strict"]
    assert not design.read(score.RESULT / "costs.json")["reached_100x"]
