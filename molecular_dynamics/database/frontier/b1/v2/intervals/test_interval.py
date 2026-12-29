import itertools
import math
import unittest

import estimate
import fixtures_ci
import stats_ci


def entry(at, duration, right=False, left=False):
    return dict(confirmed=at, duration=duration, state=0, right_censored=right, left_censored=left)


class Intervals(unittest.TestCase):
    def test_binomial_tails(self):
        for n in range(1, 40):
            k = estimate.rank(n, 0.05)
            p = sum(math.comb(n, i) for i in range(k)) / 2**n
            self.assertLessEqual(p, 0.0125)
            self.assertGreater(p + math.comb(n, k) / 2**n, 0.0125)

    def test_known_median(self):
        self.assertEqual(fixtures_ci.median([(1, 0.02)]), 35)
        self.assertEqual(fixtures_ci.median([(1, 0.02)], 3), 37)
        self.assertEqual(fixtures_ci.median([(0.68, 0.50), (0.32, 0.01)], 3), 28)

    def test_out_of_order_exits(self):
        # Early confirmation wins even if that visit ends much later.
        logs = [[entry(1, 80)], [entry(5 * i, 4) for i in range(1, 7)] + [entry(35, 3)]]
        self.assertEqual(estimate.bound(logs, 0, 7), (4, 80))
        self.assertEqual(estimate.bound(logs, 1, 7), (None, None))

    def test_unfinished_and_left_excluded(self):
        visits = [entry(i * 20, 6) for i in range(7)]
        self.assertEqual(estimate.bound([visits], 0, 7), (6, 6))
        visits[0]["left_censored"] = True
        self.assertEqual(estimate.bound([visits], 0, 7), (None, None))
        visits[0]["left_censored"] = False
        self.assertEqual(estimate.bound([visits[:-1] + [entry(120, 5, True)]], 0, 7), (None, None))
        self.assertFalse(stats_ci.covers((None, None), 7))

    def test_incomplete_slots_widen_or_withhold(self):
        observed = [entry(i * 40, i + 3) for i in range(22)]
        lo, hi = estimate.bound([observed], 0, 24)
        for x, y in itertools.product([3, 7, 20, 999], repeat=2):
            completed = observed + [entry(950, x), entry(2000, y)]
            a, b = estimate.bound([completed], 0, 24)
            self.assertLessEqual(lo, a)
            self.assertGreaterEqual(hi, b)


if __name__ == "__main__":
    unittest.main()
