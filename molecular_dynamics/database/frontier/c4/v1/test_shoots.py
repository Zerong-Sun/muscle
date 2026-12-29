import numpy as np
import pytest

from molecular_dynamics.database.frontier.c4.v1.shoots import launch


def test_initial_boundary_and_exact_budget():
    # 3 -> A -> 1 -> B. State 4 is a trap, accessible only after B.
    p = np.eye(5)[[1, 2, 4, 0, 4]]
    a, b = np.arange(5) == 0, np.arange(5) == 2
    rng = np.random.default_rng(17)
    hit, steps = launch(p, a, b, [0, 1, 2, 3], 2, rng, limit=3)
    np.testing.assert_array_equal(hit, [[0, 0], [1, 1], [1, 1], [0, 0]])
    np.testing.assert_array_equal(steps, [[2, 2], [1, 1], [0, 0], [3, 3]])
    with pytest.raises(RuntimeError, match="limit"):
        launch(p, a, b, [1, 3], 2, rng, limit=2)
    with pytest.raises(RuntimeError, match="almost surely"):
        launch(p, a, b, [4], 1, rng)
    with pytest.raises(ValueError, match="disjoint"):
        launch(p, a, a, [1], 1, rng)


def test_geometric_dwell_and_conditional_exit():
    # Exits from 1 take two steps on average. Three quarters go to B.
    # m_A = 8 + m_1 and m_1 = 2 + m_A / 4.
    p = np.array([[7, 1, 0, 0], [1, 4, 2, 1], [0, 0, 8, 0], [0, 0, 0, 8]]) / 8
    a, b = np.arange(4) == 0, np.arange(4) >= 2
    hit, steps = launch(p, a, b, [0, 1], 30000, np.random.default_rng(29))
    np.testing.assert_allclose(hit.mean(axis=1), [0, 0.75], atol=0.015)
    np.testing.assert_allclose(steps.mean(axis=1), [40 / 3, 16 / 3], atol=0.25)
    assert abs(steps[1, hit[1] == 1].mean() - 2) < 0.05
