"""Deterministic checks for B1 boundaries, censoring and complete-replica resampling."""

import unittest

import numpy as np
import visits


def _stats(qs, dt=1):
    labels, rows = zip(*(visits.label(q, 1, 0.2, 2, dt) for q in qs), strict=True)
    return visits.summarize(qs, labels, rows, dt)


class TestVisits(unittest.TestCase):
    def test_core_inclusive_and_buffer_exits(self):
        q = [-1, -0.8, -1, -1, -0.4, -0.2, 0.9, 1, 1.2, 0.3, 0.2, 1]
        labels, (a, b) = visits.label(q, 1, 0.2, 2, 2)
        np.testing.assert_array_equal(labels, [-1, -1, 0, 0, 0, -1, -1, 1, 1, 1, -1, -1])
        self.assertEqual((a["start"], a["confirmed"], a["stop"], a["duration"]), (2, 3, 5, 6))
        self.assertEqual((b["start"], b["confirmed"], b["stop"], b["duration"]), (7, 8, 10, 6))

    def test_recrossing_and_direct_jumps(self):
        q = [-1, -1, 0, -1, -1, 1, 1, -1, -1]
        labels, rows = visits.label(q, 1, 0.2, 2, 1)
        np.testing.assert_array_equal(labels, [0, 0, -1, 0, 0, 1, 1, 0, 0])
        self.assertEqual([v["revisit"] for v in rows], [False, False, False, True])
        self.assertTrue(rows[0]["left_censored"])
        self.assertTrue(rows[-1]["right_censored"])
        self.assertEqual(rows[-1]["duration"], 1)
        a, b = _stats([q, -np.asarray(q)])
        for state in (a, b):
            self.assertEqual(state["n_events"], 4)
            self.assertEqual(state["n_observed_exits"], 3)
            self.assertEqual(state["n_exits"], 2)
            self.assertEqual(state["n_replicas"], 2)
            self.assertEqual(state["n_return_replicas"], 1)
            self.assertIsNone(state["ratio"])

    def test_replicas_do_not_connect(self):
        for state in _stats([[1, 1], [-1, -1], [1, 1]]):
            self.assertEqual(state["n_exits"], 0)
            self.assertEqual(state["n_observed_exits"], 0)
            self.assertEqual(state["n_revisits"], 0)
            self.assertIsNone(state["dwell"])
        for state in _stats([[1, -1] * 20] * 3):
            self.assertEqual(state["n_events"], 0)
            self.assertIsNone(state["relaxation"])

    def test_kaplan_meier_right_censor_ties(self):
        # Exits at 2, 4 and 5, one observation censored at 2. At t=2, S=3/4.
        # At t=4, S=3/8. Dropping censored rows before handling ties changes S.
        q = [[0, 1, 1, 0, 0, 1, 1, 1], [0, 1, 1, 1, 1, 0, 0, 0], [0, 1, 1, 1, 1, 1, 0, 0]]
        b = _stats(q)[1]
        self.assertEqual((b["n_exits"], b["n_right"], b["dwell"]), (3, 1, 4))
        # Two exits and a tied censor leave S=2/3, not 1/2, at t=2.
        self.assertEqual(_stats(q[:2])[1]["dwell"], 4)
        self.assertIsNone(_stats([q[0], [0] * 4 + [1] * 4, [0] * 4 + [1] * 4])[1]["dwell"])
        self.assertEqual(_stats([q[0]])[1]["dwell"], 2)

    def test_no_spurious_relaxation(self):
        # Long constant plateaus at different levels separated by a single gap.
        # Lagged pairs cannot join these plateaus or connect separate replicas.
        for q in (
            [0, *[1] * 100, 0, *[1.4] * 100, 0],
            [0, *[1.2] * 100, 0, *[1.2] * 100, 0],
            [0, *np.linspace(1, 3, 100), 0, *np.linspace(1, 3, 100), 0],
        ):
            b = _stats([q] * 3)[1]
            self.assertIsNone(b["relaxation"])
            self.assertIsNone(b["ratio_low"])

    def test_ratio_and_exact_replica_percentiles(self):
        qs = []
        for length in (20, 30, 40):
            trace = [0, *([1.1, 1.3] * (length // 2)), 0] * 3
            qs.append(np.pad(trace, (0, 130 - len(trace))))
        b = _stats(qs, dt=2)[1]
        self.assertEqual((b["dwell"], b["relaxation"], b["ratio"]), (60, 2, 30))
        self.assertEqual((b["ratio_low"], b["ratio_high"]), (20, 40))
        self.assertEqual(b["ratio_valid_fraction"], 1)
        # One unavailable replica makes 1/27 of draws unidentifiable.
        qs[-1] = np.zeros_like(qs[-1])
        b = _stats(qs, dt=2)[1]
        self.assertEqual(b["ratio"], 20)
        self.assertAlmostEqual(b["ratio_valid_fraction"], 26 / 27)
        self.assertIsNone(b["ratio_low"])
        self.assertIsNone(b["ratio_high"])

    def test_bad_inputs(self):
        for args in (
            ([np.nan], 1, 0.2, 2, 1),
            ([1], 1, 1, 2, 1),
            ([1], 1, 0.2, 2.5, 1),
            ([1], 1, 0.2, 2, 0),
        ):
            with self.assertRaises(ValueError):
                visits.label(*args)
        q = [0, 1, 1, 0]
        lab, rows = visits.label(q, 1, 0.2, 2, 1)
        with self.assertRaises(ValueError):
            visits.summarize([q], [lab], [rows], 2)
        with self.assertRaises(ValueError):
            visits.summarize([q], [np.zeros(4)], [rows], 1)


if __name__ == "__main__":
    unittest.main()
