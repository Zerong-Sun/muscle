"""Check eligibility, train-only fitting, model selection and integrated scoring."""

import unittest

import numpy as np
from design import EARLY, EXTRA, TRAIN, contexts
from estimate import RiskTable
from measure import supremum
from panel import labels, stream, truth
from reference import training


class EstimateTests(unittest.TestCase):
    def test_profile_exposure_and_unknown_onset(self):
        state = np.array(contexts(2))[:, :1]
        t = np.tile([0.5, 1.0, 4.0, 5.0, 25.0], (len(state), 25))
        j = np.where((t == 1) | (t == 5), -1, 1 - state)
        data = RiskTable(t, j, t < 25.0, 2, True)
        fit = data.at(np.array([2.0, 2.0]), "given")
        np.testing.assert_allclose(fit.rates[0, :, 1], [1 / 5.5, 1 / 5])
        self.assertAlmostEqual(
            data.profile(0, np.array([2.0]))[0], 50 * np.log((10.5 / 2) ** 2 / (5.5 * 5))
        )
        with self.assertRaises(ValueError):
            data.at([10.0, 10.0], "given")
        with self.assertRaises(ValueError):
            RiskTable(t, j, t < 0, 2, False)

    def test_development_model_selection(self):
        for case, kind in (
            ("null", "constant"),
            ("triple_early", "shared"),
            ("memory_mixed", "by_state"),
        ):
            ctx, r, cuts = truth(case, 101, dev=True)
            raw = training(stream(case, 101, 1, dev=True), r, labels(cuts, ctx), TRAIN, EXTRA)
            train = RiskTable(**raw, n=len(cuts), history=case.startswith("memory"))
            fit = train.learn()
            self.assertEqual(fit.kind, kind)
            np.testing.assert_allclose(fit.cuts, labels(cuts, ctx), atol=0.06)
            raw["duration"][~raw["known"]] *= 1000
            changed = RiskTable(**raw, n=len(cuts), history=case.startswith("memory")).learn()
            np.testing.assert_array_equal(fit.cuts, changed.cuts)
            np.testing.assert_array_equal(fit.rates, changed.rates)

    def test_off_grid_and_evaluation_time_are_distinct(self):
        ctx, r, cuts = truth("triple_early", 73, dev=True)
        self.assertTrue((cuts < EARLY).all())
        from process import analytic

        y = analytic(r, labels(cuts, ctx), ctx, [EARLY], EARLY)
        np.testing.assert_allclose(y["early"], y["cif"][:, 0])
        self.assertTrue(np.all(y["early"].sum(1) > 1 - np.exp(-r[:, 0].sum(1) * cuts[0])))

    def test_continuous_check_catches_between_observation_points(self):
        # CDF values at both sample jumps are .7 and .8. The largest discrepancy
        # is .7, just before the first event, not at the right-hand limit.
        y = dict(
            rates=np.array([[[0.0, 1.0], [0.0, 1.0]]]),
            cuts=np.zeros(1),
            exit=np.array([[0.0, 1.0]]),
        )
        t = -np.log([[0.3, 0.2]])
        np.testing.assert_allclose(supremum(y, t, np.ones_like(t)), [0.7, 0.7])
