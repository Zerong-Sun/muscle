"""Constructed edge cases independent of the randomized validation."""

from itertools import product

import numpy as np
import pytest

from molecular_dynamics.database.frontier.c5.v1.controls.sample import (
    CONFIG,
    deadline,
    launch,
    summarize,
    u_stat,
)
from molecular_dynamics.database.frontier.c5.v1.controls.score import classify, truth


def test_u_removes_the_diagonal():
    # Exactly average all outcomes of two independent Bernoulli pairs.
    p = np.array([0.25, 0.75, 0.25, 0.75])
    avg = naive = 0.0
    for y in map(np.array, product((0, 1), repeat=4)):
        probability = np.where(y, p, 1 - p).prod()
        d = y[1::2] - y[::2]
        avg += probability * u_stat(d)
        naive += probability * d.mean() ** 2
    assert avg == pytest.approx(0.25)
    assert naive > avg
    assert u_stat([1, -1]) == -1
    for bad in ([1], [0, 2], []):
        with pytest.raises(ValueError):
            u_stat(bad)


def test_unresolved_is_neither_exit():
    hit, steps = deadline(np.array([[1, 0], [0, 1]]), np.array([[4, 5], [3, 2]]), 4)
    np.testing.assert_array_equal(hit, [[1, -1], [0, 1]])
    np.testing.assert_array_equal(steps, [[4, 4], [3, 2]])
    obs = summarize(hit, steps)
    assert obs["unknown0"] == 1
    assert obs["q0"] is obs["q1"] is obs["U"] is obs["t0"] is None


def test_exact_control_values():
    specs = {s["case"]: s for s in CONFIG["cases"]}
    q, t = truth(specs["clock_only"])
    np.testing.assert_allclose(q, [0.6, 0.6])
    np.testing.assert_allclose(t, [20, 4])
    q, t = truth(specs["switching"])
    np.testing.assert_allclose(q, [47 / 85, 62 / 85])
    np.testing.assert_allclose(t, [180 / 17, 100 / 17])
    q, t = truth(specs["deadline"])
    np.testing.assert_allclose(q, [0.6 * (1 - 0.95**4), 0.6 * (1 - 0.75**4)])
    assert t is None


def test_deterministic_exits_and_ambiguous_intervals():
    spec = dict(exit=[1.0, 1.0], b=[0.0, 1.0], switch=0.0)
    for side in (0, 1):
        hit, ticks = launch(spec, side, 123, 12)
        np.testing.assert_array_equal(hit, side)
        np.testing.assert_array_equal(ticks, 1)
    assert classify(0, 0.1, 0, 0) == "inconclusive"
    assert classify(0, 0, 0, 0.3) == "inconclusive"
    assert classify(0.2, 0.3, 0.3, 0.4) == "both"
