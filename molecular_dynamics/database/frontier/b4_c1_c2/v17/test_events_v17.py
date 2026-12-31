"""Reference and synthetic checks. Only the local CPU and NumPy are needed."""

import sys
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np


def isolated():
    with patch.dict(sys.modules), patch.object(sys, "path", sys.path.copy()):
        for name in ("semimarkov", "run", "endpoint"):
            sys.modules.pop(name, None)
        sys.path.insert(0, str(Path(__file__).resolve().parent))
        import endpoint
        import run
        import semimarkov

        return semimarkov, run, endpoint


sm, report, ep = isolated()


class EventTests(unittest.TestCase):
    def test_lock_requires_two_and_same_state_does_not_reset(self):
        c, o, m = [0.7] * 3, [0.9] * 3, [0.8] * 3
        d = [c, c, o, m, c, c, [0.9, 0.9, 0.7], o, o, m, o, o, c, c]
        rows = sm.episodes(d, 3)
        self.assertEqual(
            [(r["start"], r["stop"], r["unknown"], r["event"]) for r in rows],
            [(1, 8, True, True), (8, 13, False, True), (13, 13, False, False)],
        )
        self.assertEqual(rows[0]["channel"], 2)
        self.assertEqual(rows[1]["ties"], 3)
        self.assertEqual(sm.episodes(d[:9], 3)[0], rows[0])
        self.assertEqual(sm.episodes([c, o, c, o], 1), [])
        self.assertEqual(
            sm.classify(np.asarray([[0.77] * 3, [0.83] * 3])).tolist(), ["middle", "open"]
        )

    def test_censor_exposure_and_likelihood(self):
        rows = [
            dict(state="closed", unknown=unknown, replica=0, duration=d, event=event, channel=2)
            for unknown, d, event in [
                (True, 7, True),
                (False, 11, True),
                (False, 50, False),
                (False, 1, False),
            ]
        ]
        model = sm.fit(rows)
        self.assertEqual(model["closed"]["exposure"], [18, 41, 0, 0])
        self.assertEqual(model["closed"]["events"], [0, 1, 0, 0])
        q, c = sm.probabilities(model, "closed")
        self.assertAlmostEqual(
            report.nll(model, rows[1])[1], -np.log((1 - q[0]) ** 9 * q[1] * c[1, 2])
        )
        self.assertAlmostEqual(
            report.nll(model, rows[2])[0], -np.log((1 - q[0]) ** 9 * (1 - q[1]) ** 40)
        )
        self.assertEqual(report.nll(model, rows[3]), (0.0, 0.0))

    def test_residual_life_and_mass(self):
        model = sm.fit_reference()
        for age in (0, 1, 10, 11, 50, 100, 201, 380):
            for state in sm.STATES:
                q = sm.distribution(model, state, age, 100)[0]
                now = sm.distribution(model, state, 0, age)[0]
                later = sm.distribution(model, state, 0, age + 100)[0]
                np.testing.assert_allclose(q[1:], (later[1:] - now[1:]) / now[0], atol=1.0e-14)
                self.assertAlmostEqual(q.sum(), 1.0)
                self.assertTrue((q >= 0).all())
        self.assertEqual(sm.distribution(model, "open", 0, 1)[0, 0], 1.0)
        for bad in (1.25, -1, np.nan):
            with self.assertRaises(ValueError):
                sm.distribution(model, "open", bad, 1)

    def test_scenario_gate(self):
        model = sm.load_model()
        x = np.zeros((56, 3))
        x[50, 0] = 0.8
        self.assertIsNone(sm.predict_ca(model, x)["p_switch"])
        x[50, 0] = 1.0
        p = sm.predict_ca(model, x)
        self.assertEqual(p["state"], "open")
        self.assertFalse(p["supported"])
        self.assertEqual(p["status"], "unconfirmed_scenario")
        self.assertAlmostEqual(sum(p["channel_prob"]), p["p_switch"])
        self.assertLess(p["lower"], p["upper"])
        self.assertFalse(sm.predict_ca(model, x, confirmed=True)["supported"])
        with self.assertRaises(ValueError):
            sm.predict_ca(model, x[:-1])

    def test_full_replica_separation(self):
        refs = sm.load_refs()
        rows = [r for i, ref in enumerate(refs) for r in sm.episodes(sm.distances(ref), i)]
        baseline = sm.fit_reference()
        self.assertEqual(sm.load_model(), baseline)
        refs[2:] = np.nan
        with patch.object(sm, "load_refs", return_value=refs):
            self.assertEqual(baseline, sm.fit_reference())
        self.assertEqual(sum(r["event"] for r in rows), 13)
        self.assertEqual(sum(r["event"] and not r["unknown"] for r in rows), 8)
        scores = report.evaluate(rows)
        for r in scores["predictions.csv"]:
            self.assertNotIn(str(r["replica"]), r["train"].split("|"))
            self.assertLessEqual(r["start"] + r["horizon_ns"], 399)
        first = scores["scores.csv"][2]
        self.assertEqual((first["horizon_ns"], first["starts"], first["events"]), (100, 6, 3))
        self.assertAlmostEqual(first["brier"], 0.13912767521278888)
        endpoint = ep.replay(rows)[1][0]
        self.assertEqual(endpoint["returns"], 1)
        self.assertAlmostEqual(endpoint["state_brier"], 0.07344678901275985)

    def test_nonzero_age_and_direct_jump_clock(self):
        # First jump after residual one step. Later jumps require two steps.
        model = sm.fit([])
        rng = np.random.default_rng(10)
        for state in sm.STATES:
            model[state]["beta"] = [0.0] * 4
        records = sm.draw_events(model, "closed", age_ns=10, horizon_ns=7, rng=rng)
        self.assertEqual([r["time_ns"] for r in records], [1, 3, 5, 7, 7])
        self.assertEqual(sum(r["wait_ns"] for r in records), 7)
        self.assertFalse(records[-1]["event"])
        p = sm.endpoint_forecast(model, "closed", age_ns=10, horizon_ns=7)
        self.assertEqual((p["p_open"], p["p_return"], p["expected_events"]), (0.0, 1.0, 4.0))

    def test_repeated_returns_match_direct_draws(self):
        model = sm.fit([])
        rng = np.random.default_rng(713)
        p = sm.endpoint_forecast(model, "open", age_ns=5, horizon_ns=120)
        counts = np.array(
            [
                len(sm.draw_events(model, "open", age_ns=5, horizon_ns=120, rng=rng)) - 1
                for _ in range(10000)
            ]
        )
        self.assertAlmostEqual(p["expected_events"], counts.mean(), delta=0.04)
        self.assertAlmostEqual(p["p_return"], (counts >= 2).mean(), delta=0.02)
        self.assertAlmostEqual(p["p_open"], (counts % 2 == 0).mean(), delta=0.02)

    def test_synthetic_known_kernel(self):
        rows = report.synthetic()
        self.assertLess(max(max(row["direct_error"], row["fit_error"]) for row in rows), 0.02)


if __name__ == "__main__":
    unittest.main()
