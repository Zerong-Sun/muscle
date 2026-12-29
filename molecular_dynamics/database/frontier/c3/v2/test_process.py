"""Checks against closed forms and stochastic draws using an independent test fixture."""

import unittest
from itertools import product

import numpy as np
import process
from numpy.testing import assert_allclose, assert_array_equal


def fixture(n):
    ctx = [(i, p, d, w) for i, p, d, w in product(range(n), range(n), (-1, 1), (0, 1)) if i != p]
    rates = np.zeros((len(ctx), 2, n))
    for k, (s, _, _, _) in enumerate(ctx):
        rates[k, :, (s + 1) % n] = (0.15, 0.9)
        rates[k, :, (s - 1) % n] += (0.35, 0.1)
    cuts = np.tile([0.5, 2.0, 4.0, 6.0], len(ctx) // 4)
    return rates, cuts, ctx


class ProcessTests(unittest.TestCase):
    def setUp(self):
        self.rng = np.random.default_rng(131)

    def test_fixed_evaluation_time_and_mass(self):
        rates, cuts, ctx = fixture(3)
        result = process.analytic(rates, cuts, ctx, [0.0, 1.0, 2.0, 5.0], 1.0)
        expected = np.array(
            [
                0.30 * (1 - np.exp(-0.25)) + 0.90 * np.exp(-0.25) * (1 - np.exp(-0.5)),
                0.30 * (1 - np.exp(-0.50)),
            ]
        )
        assert_allclose(result["early"][:2, 1], expected)
        assert_allclose(result["early"], result["cif"][:, 1])
        assert_allclose(result["cif"].sum(-1) + result["survival"], 1.0)
        assert_allclose(result["exit"].sum(-1), 1.0)
        self.assertTrue((np.diff(result["cif"], axis=1) >= 0).all())
        self.assertTrue((result["hit"][16:] == 0).all())

    def test_joint_draws(self):
        rates, cuts, ctx = fixture(3)
        dist = process.analytic(rates, cuts, ctx, [1.0, 2.0], 1.3)
        ids = np.repeat([0, 1, 3], 60_000)
        wait, j = process.draw(self.rng, rates, cuts, ids, np.zeros(len(ids)))
        for k in (0, 1, 3):
            t, plus = wait[ids == k], j[ids == k] == 1
            assert_allclose(t.mean(), dist["mean"][k], atol=0.032)
            assert_allclose(plus.mean(), dist["exit"][k, 1], atol=0.009)
            assert_allclose(((t <= 1.3) & plus).mean(), dist["early"][k, 1], atol=0.009)
            assert_allclose(np.corrcoef(t, plus)[0, 1], dist["corr"][k], atol=0.017)
            lo, hi = dist["interval"][k]
            assert_allclose([(t < lo).mean(), (t > hi).mean()], 0.025, atol=0.004)

    def test_residual_time_and_reentry(self):
        rates, cuts, ctx = fixture(3)
        ids = np.repeat([0, 1], 50_000)
        ages = np.ones(len(ids))
        # Same initial age straddles two different entry-specific cuts.
        mid, age, path = process.advance(self.rng, rates, cuts, ctx, ids, ages, 1.0, [0.0, 1.0])
        assert_allclose((age == 2).reshape(2, -1).mean(1), np.exp([-1.0, -0.5]), atol=0.009)
        assert_array_equal(path[:, 0], 0)
        assert_array_equal(path[:, 1], np.array(ctx)[mid, 0])
        end, _, _ = process.advance(self.rng, rates, cuts, ctx, mid, age, 1.0)
        direct, _, _ = process.advance(self.rng, rates, cuts, ctx, ids, ages, 2.0)
        for k in (0, 1):
            lhs = np.bincount(end[ids == k], minlength=len(ctx)) / 50_000
            rhs = np.bincount(direct[ids == k], minlength=len(ctx)) / 50_000
            assert_allclose(lhs, rhs, atol=0.008)

    def test_no_change_and_exponential_limit(self):
        rates, cuts, ctx = fixture(2)
        rates[:, 1] = rates[:, 0]
        curve = [0.0, 1.0, 3.0]
        exp = process.analytic(rates, cuts * 0, ctx, curve, 1.2)
        split = process.analytic(rates, cuts, ctx, curve, 1.2)
        for key in exp:
            assert_allclose(exp[key], split[key], atol=1e-14)
        self.assertTrue(np.isnan(exp["corr"]).all())
        assert_allclose(exp["mean"], 2.0)
        assert_allclose(exp["hit"][:4], 2.0)
        ids = np.zeros(50_000, dtype=int)
        _, _, x = process.advance(self.rng, rates, cuts * 0, ctx, ids, ids, 3.0, curve)
        assert_allclose(
            process.occupancy(x, 1, 2)[0, :, 0], 0.5 + 0.5 * np.exp(-np.array(curve)), atol=0.008
        )

    def test_invalid_inputs(self):
        rates, cuts, ctx = fixture(3)
        for bad in (-cuts, cuts * np.nan, cuts[:-1]):
            with self.assertRaises(ValueError):
                process.analytic(rates, bad, ctx, [1.0], 1.0)
        with self.assertRaises(ValueError):
            process.draw(self.rng, rates, cuts, [0], [-1.0])
        with self.assertRaises(ValueError):
            process.advance(self.rng, rates, cuts, ctx, [0], [0.0], 1.0, [2.0])
        with self.assertRaises(ValueError):
            process.advance(self.rng, rates, cuts, ctx, [len(ctx)], [0.0], 1.0)
        with self.assertRaises(ValueError):
            process.analytic(rates, cuts, [ctx[0]] * len(ctx), [0.0], 1.0)
