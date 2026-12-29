"""Tests of the C4 equations independent of short-trajectory fitting."""

import numpy as np

from molecular_dynamics.database.frontier.c4.v1.grid import continuum, grid, grid_diagnostics


def test_flat_analytic():
    x, _, _, mu, q, m = grid("flat", 48)
    q_ref, m_ref, mean_ref = continuum("flat", x)
    exact_q = np.clip((x + 0.75) / 1.5, 0, 1)
    exact_m = np.maximum((2.25**2 - (x + 1.5) ** 2) / 2, 0)
    for actual in (q, q_ref):
        np.testing.assert_allclose(actual, exact_q, atol=1e-12, rtol=0)
    for actual in (m, m_ref):
        np.testing.assert_allclose(actual, exact_m, atol=1e-12, rtol=0)
    # The exact node values still incur a trapezoidal integration error in mu.
    assert abs(mean_ref - 2.4375) < 1e-12
    assert abs(mean_ref - mu @ m - (3 / 48) ** 2 / 12) < 1e-12


def test_reflection_and_boundaries():
    x, v, L, mu, q, m = grid("triple", 24)
    np.testing.assert_allclose(L.sum(axis=1), 0, atol=1e-12)
    assert np.array_equal(L > 0, np.abs(np.subtract.outer(np.arange(25), np.arange(25))) == 1)
    rho = np.exp(-v)
    rho[[0, -1]] *= 0.5
    flow = rho[:, None] * L
    np.testing.assert_allclose(flow, flow.T, atol=1e-12, rtol=0)
    rho[x > -0.75] = 0
    rho[x == -0.75] *= 0.5
    np.testing.assert_allclose(mu, rho / rho.sum())
    assert np.all(q[x <= -0.75] == 0) and np.all(q[x >= 0.75] == 1)
    assert np.all(m[x < 0.75] > 0) and np.all(m[x >= 0.75] == 0)
    assert np.all(np.diff(q) >= 0) and np.all(np.diff(m) <= 0)


def test_mesh_convergence():
    rows = list(grid_diagnostics())
    assert len(rows) == 12
    for row in rows:
        assert max(row["q_residual"], row["m_residual"]) < 1e-9
        assert row["boundary_residual"] == 0
    for system in ("double", "triple"):
        results = [row for row in rows if row["system"] == system]
        assert [row["n"] for row in results] == [24, 48, 96, 192]
        for field in ("q_max_abs", "m_max_abs", "mu_m_rel_abs"):
            errors = np.array([row[field] for row in results])
            ratio = errors[:-1] / errors[1:]
            assert np.all((ratio > 3.5) & (ratio < 4.5))


def test_invalid_inputs():
    for n in (0, -4, 6, 8.0):
        with np.testing.assert_raises(ValueError):
            grid("flat", n)
    with np.testing.assert_raises(ValueError):
        grid("unknown", 24)
    with np.testing.assert_raises(ValueError):
        continuum("flat", [0, 2])
