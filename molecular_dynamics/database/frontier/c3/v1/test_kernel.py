"""Independent numerical and eligibility checks for the synthetic C3 clocks."""

import unittest
from dataclasses import replace

import benchmark
import kernel
import numpy as np
from numpy.testing import assert_allclose
from protocol import CURVE, CUT, MODELS, SYSTEMS, contexts


class FitTests(unittest.TestCase):
    def setUp(self):
        state = np.array(contexts(2))[:, :1]
        # Two exits, two censored paths, and an arbitrarily long unknown first visit.
        t = np.tile([0.5, 1, 4, 5, 1e6], (len(state), 20))
        j = np.where((t == 1) | (t == 5), -1, 1 - state)
        self.data = kernel.Episodes(t, j, t < 1e6)
        self.channel = np.arange(len(state)), 1 - state.ravel()

    def test_exposure_includes_censoring_but_excludes_unknown_starts(self):
        rows, dest = self.channel
        for model in MODELS:
            rates = kernel.fit(self.data, 2, model)
            expected = [2 / 10.5] * 2 if model == "ctmc" else [1 / 5.5, 1 / 5]
            assert_allclose(rates[rows, :, dest], np.tile(expected, (len(rows), 1)))
            assert_allclose(rates[rows, :, 1 - dest], 0)

    def test_only_history_conditions_on_entrance_marks(self):
        t = self.data.duration.copy()
        t[0, t[0] == 4] = 9
        data = replace(self.data, duration=t)
        h = kernel.fit(data, 2, "history")
        assert_allclose(h[:2, 1, 1], [1 / 10, 1 / 5])
        for model in ("semi", "ctmc"):
            pooled = kernel.fit(data, 2, model)
            assert_allclose(pooled[0], pooled[1])

    def test_invalid_or_unidentified_clock(self):
        t = self.data.duration
        for change in (
            dict(unit="ps"),
            dict(continuous=False),
            dict(valid_time=False),
            dict(known=np.zeros_like(t, dtype=bool)),
            dict(known=t < CUT),
            dict(duration=t * np.nan),
            dict(duration=-t),
            dict(dest=np.zeros_like(self.data.dest)),
            dict(dest=-np.ones_like(self.data.dest)),
        ):
            with self.subTest(field=next(iter(change))), self.assertRaises(ValueError):
                kernel.fit(replace(self.data, **change), 2, "history")


class ClockTests(unittest.TestCase):
    def setUp(self):
        self.rng = np.random.default_rng(1729)

    def test_age_is_conditioned_on_survival(self):
        h = benchmark.rates("triple", contexts(3))
        t = np.array(CURVE)
        for age in (CUT / 2, CUT, 2 * CUT):
            residual = kernel.survival(h, t, age)
            assert_allclose(residual, kernel.survival(h, t + age) / kernel.survival(h, [age]))
        self.assertAlmostEqual(residual[0, -1], np.exp(-0.68 * t[-1]), places=12)
        for age in (-1, np.nan):
            with self.assertRaises(ValueError):
                kernel.survival(h, t, age)

    def test_integrals_and_first_passage(self):
        self.assertEqual(CUT, benchmark.CUT)
        for case, n in SYSTEMS.items():
            ctx = contexts(n)
            h = benchmark.rates(case, ctx)
            result = kernel.analytic(h)
            mean, hit = benchmark.exact(h, ctx, n - 1)
            assert_allclose(result["mean"], mean)
            assert_allclose(result["hit"], hit)
            assert_allclose(result["exit"].sum(1), 1)
            assert_allclose(result["early"].sum(1), 1 - kernel.survival(h, CUT))
            if n == 2:
                self.assertTrue(np.isnan(result["corr"]).all())
                assert_allclose(hit, np.where(np.array(ctx)[:, 0] == 0, 9, 0))

    def test_joint_law_with_independent_sampler(self):
        h = benchmark.rates("triple", contexts(3))
        result = kernel.analytic(h)
        wait, dest = benchmark.draw(self.rng, np.repeat(h[:1], 80_000, axis=0))
        plus = dest == 1
        assert_allclose(plus.mean(), result["exit"][0, 1], atol=0.008)
        assert_allclose((plus & (wait < CUT)).mean(), result["early"][0, 1], atol=0.008)
        assert_allclose(np.corrcoef(wait, plus)[0, 1], result["corr"][0], atol=0.015)

    def test_two_well_time_course(self):
        h = benchmark.rates("double", contexts(2))
        ids = np.zeros(30_000, dtype=int)
        lags = np.array([0, 1, 4, 8])
        _, _, path = kernel.advance(self.rng, h, ids, ids, 8, lags)
        # P(A at t | A at 0) = pi_A + pi_B exp(-(k_AB + k_BA) t).
        p = kernel.occupancy(path, 1, 2)
        assert_allclose(p[0, :, 0], 0.9 + 0.1 * np.exp(-10 * lags / 9), atol=0.009)

    def test_history_and_age_survive_continuation(self):
        ctx = np.array(contexts(3))
        h = benchmark.rates("memory", ctx)
        ids = np.zeros(40_000, dtype=int)
        start = np.ones_like(ids, dtype=float)
        mid, ages, _ = kernel.advance(self.rng, h, ids, start, 1)
        stayed = ages == 2
        assert_allclose(stayed.mean(), kernel.survival(h, 1, 1)[0], atol=0.01)
        assert_allclose(mid[stayed], ids[stayed])
        end, age, _ = kernel.advance(self.rng, h, mid, ages, 1)
        still = age == 3
        assert_allclose(still.mean(), kernel.survival(h, 2, 1)[0], atol=0.01)
        direct, _, _ = kernel.advance(self.rng, h, ids, start, 2)
        assert_allclose(np.bincount(end) / len(end), np.bincount(direct) / len(end), atol=0.012)
