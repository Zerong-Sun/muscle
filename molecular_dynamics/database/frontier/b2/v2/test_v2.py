"""Regression checks for the paired cost and verification rules."""

import unittest

import numpy as np
from analyze import bootstrap, budget_rows
from crosscheck import intersection
from select_checks import sample


class ReviewTests(unittest.TestCase):
    def test_sampling(self):
        f = np.arange(1, 11) * 20
        np.testing.assert_array_equal(sample(f, 100), [20, 40, 60, 80, 100])
        np.testing.assert_array_equal(sample(f, 200), [40, 80, 120, 160, 200])
        for steps in (0, 20, 92, 120, 300):
            with self.assertRaises(ValueError):
                sample(f, steps)

    def test_no_skipping_and_deduplication(self):
        slots = [
            dict(placed_sha256=h, cumulative_s=c, kept_group=1, same_group=1, large=1, adjusted=0)
            for h, c in zip("aabc", (12, 19, 21, 22), strict=True)
        ]
        lookup = {r["cap_s"]: r for r in budget_rows({}, slots, 9)}
        self.assertEqual(lookup[20]["completed"], 2)
        self.assertEqual(lookup[20]["large"], 1)
        self.assertEqual(lookup[10]["completed"], 0)
        self.assertEqual(lookup["all"]["large"], 3)

    def test_group_identity(self):
        a = "4-9 5-10 6-11 7-12"
        self.assertFalse(intersection(a, "4-9 5-10", "6-11 7-12")[1])
        self.assertTrue(intersection(a, "4-9 5-10", "4-9 5-10 6-11")[1])
        shared = "4-9 4-10"
        self.assertFalse(intersection(shared, shared, shared)[1])

    def test_matched_families(self):
        delta = np.array([[2, 1], [-2, -1], [0, 0]])
        np.testing.assert_array_equal(bootstrap(delta, ["a", "a", "b"]), [0.0, 0.0])
        np.testing.assert_array_equal(bootstrap(delta + 1, ["a", "a", "b"]), [1.0, 1.0])


if __name__ == "__main__":
    unittest.main()
