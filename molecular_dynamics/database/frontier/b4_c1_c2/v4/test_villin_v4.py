import tempfile
import unittest
from pathlib import Path

import experiment as e
import numpy as np


class IncrementTests(unittest.TestCase):
    def test_known_prefix_not_reweighted(self):
        h = np.arange(26.0, dtype=float).reshape(2, 13)
        chosen = np.array([0])
        y = h[chosen].copy()
        y[:, 9] += 2
        result = e.aggregate(h, chosen, np.array([1.7]), y)
        np.testing.assert_array_equal(result[:5], h[:, :5].mean(0))
        self.assertAlmostEqual(result[9], h[:, 9].mean() + 3.4)
        self.assertAlmostEqual(result[-1], h[:, -1].mean())

    def test_conditional_expectation(self):
        h = np.array([[2.0, -1.0, 1.0], [6.0, -2.0, 1.0]])
        y = np.array([[3.0, 4.0, 1.0], [-2.0, 2.0, 1.0]])
        total = np.zeros(3)
        for i, p in enumerate((0.6, 0.4)):
            for q, target in ((0.1, 0.4), (0.9, 0.6)):
                w = np.array([target / q / (2 * p)])
                total += p * q * e.aggregate(h, np.array([i]), w, y[[i]])
        np.testing.assert_allclose(total, y.mean(0), atol=1e-13)

    def test_gaussian_change_of_measure(self):
        u, wt = np.polynomial.hermite.hermgauss(80)
        z = np.concatenate((np.sqrt(2) * u, np.sqrt(2) * u + 0.5))
        ratio = 2 / (1 + np.exp(0.5 * z - 0.125))
        mass = np.tile(wt, 2) * ratio / (2 * np.sqrt(np.pi))
        np.testing.assert_allclose([mass.sum(), mass @ z, mass @ (z**2)], [1, 0, 1], atol=1e-13)

    def test_seeds_independent(self):
        seeds = [
            e.seed(arm, i, k, j)
            for arm, n in e.ARMS.items()
            for i in range(48)
            for k in range(3)
            for j in range(2 * n)
        ]
        self.assertEqual(len(seeds), len(set(seeds)))

    def test_check_limits_and_sparse_parentage(self):
        delta = np.zeros((4, 13))
        weights = np.array([1.0, 0.0, 1.0, 0.0])
        self.assertTrue(e.quality(delta, weights)["passes"])
        self.assertFalse(e.quality(delta, np.array([1.0, 0.0, 0.0, 0.0]))["passes"])
        delta[:, 10] = 0.00201
        self.assertFalse(e.quality(delta, weights)["passes"])

    def test_prospective_decision(self):
        archived = e.DEFAULT.parent / "Analysis"
        with tempfile.TemporaryDirectory() as folder:
            dest = Path(folder) / "replay"
            e.evaluate(e.DEFAULT, dest, archived)
            expected = e.read(archived / "scores.json")
            actual = e.read(dest / "scores.json")
            for arm in e.ARMS:
                for k in ["point", "raw", "error_ci", "unresolved"]:
                    np.testing.assert_allclose(actual[arm][k], expected[arm][k], atol=1e-12)
                for key in ["quality", "raw_quality"]:
                    for k in actual[arm][key]:
                        self.assertAlmostEqual(actual[arm][key][k], expected[arm][key][k])
                np.testing.assert_allclose(
                    np.loadtxt(dest / f"{arm}.csv", delimiter=",", skiprows=1),
                    np.loadtxt(archived / f"{arm}.csv", delimiter=",", skiprows=1),
                    atol=1e-12,
                )
            np.testing.assert_allclose(actual["excess_error_upper"], expected["excess_error_upper"])
            self.assertFalse(actual["strict"] or actual["margin"])
            decision = e.read(dest / "decision.json")
            self.assertEqual(decision, e.read(archived / "decision.json"))
            self.assertFalse(decision["supports_100x"])

    def test_saved_selection_and_forgery(self):
        pos, mass = e.s.anchors()
        ca = e.s.ca_index()
        sigma = np.sqrt(0.00831446261815324 * 300 / mass)
        file = e.DEFAULT / "joint-0/00.npz"
        y, _, w = e.reconstruct(file, "joint", 0, ca, pos[ca], sigma)
        self.assertEqual(y[-1], 1)
        self.assertEqual(np.count_nonzero(w), 1)
        with np.load(file, allow_pickle=False) as d:
            x = {k: d[k] for k in d.files}
        with tempfile.TemporaryDirectory() as folder:
            p = Path(folder) / "fake.npz"
            x["parents"] = 1 - x["parents"]
            np.savez(p, **x)
            with self.assertRaises(AssertionError):
                e.reconstruct(p, "joint", 0, ca, pos[ca], sigma)
            x["suffix"][0, 0, 0, 0] = np.nan
            np.savez(p, **x)
            with self.assertRaises(ValueError):
                e.reconstruct(p, "joint", 0, ca, pos[ca], sigma)


if __name__ == "__main__":
    unittest.main()
