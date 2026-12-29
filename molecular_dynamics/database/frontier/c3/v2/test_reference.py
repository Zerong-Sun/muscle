"""Check the independent reference sampler without importing any candidate modules."""

import unittest
from itertools import product
from pathlib import Path
from runpy import run_path

import numpy as np

HERE = Path(__file__).resolve().parent
REF = run_path(str(HERE / "reference.py"))


def entries(n):
    return [(i, p, d, w) for i, p, d, w in product(range(n), range(n), (-1, 1), (0, 1)) if i != p]


class ReferenceTests(unittest.TestCase):
    def test_v1_archive_agrees_exactly(self):
        """Match one v1 trial, including truncation, censoring and every saved state."""
        archive = HERE.parent / "v1/results/2026-12-29/c3-001"
        ctx = entries(3)
        rates = REF["hazard"]("memory", ctx)
        cuts = np.full(len(ctx), 2.0)
        run = 3
        train = REF["training"](
            np.random.default_rng([2026122903, 2, run, 1, 0]), rates, cuts, 1536, 128
        )
        test = REF["holdout"](
            np.random.default_rng([2026122903, 2, run, 4, 0]),
            rates,
            cuts,
            ctx,
            2048,
            (1, 2, 4, 8, 16),
        )
        for name, result in (("train", train), ("heldout", test)):
            with np.load(archive / f"memory_{name}.npz") as original:
                self.assertEqual(set(result), set(original.files))
                for key, values in result.items():
                    expected = original[key][run]
                    self.assertEqual(values.dtype, expected.dtype)
                    np.testing.assert_array_equal(values, expected)

    def test_nonuniform_changes_match_survival_and_mark_law(self):
        # Same starting state and risks, different time of switching.
        cuts = np.array([0.0, 0.37, 1.23, 3.87, 50.0, np.inf])
        rates = np.tile([[[0.0, 0.1, 0.2], [0.0, 0.9, 0.1]]], (len(cuts), 1, 1))
        count = 40_000
        ids = np.repeat(np.arange(len(cuts)), count)
        wait, dest = REF["draw"](np.random.default_rng(721), rates, cuts, ids)
        t = wait.reshape(len(cuts), -1)
        plus = dest.reshape(len(cuts), -1) == 1
        survived = np.exp(-0.3 * cuts)
        np.testing.assert_allclose((t > cuts[:, None]).mean(1), survived, atol=0.009)
        np.testing.assert_allclose(plus.mean(1), (1 - survived) / 3 + survived * 0.9, atol=0.009)
        np.testing.assert_allclose(
            (plus & (t < cuts[:, None])).mean(1), (1 - survived) / 3, atol=0.009
        )
        np.testing.assert_allclose(t.mean(1), (1 - survived) / 0.3 + survived, atol=0.06)

    def test_constant_risk_with_irrelevant_thresholds(self):
        ctx = entries(2)
        rates = REF["hazard"]("double", ctx)
        cuts = np.linspace(0.01, 31, len(ctx))
        lags = np.array([0.0, 1.0, 4.0, 8.0])
        count = 10_000
        raw = REF["holdout"](np.random.default_rng(314), rates, cuts, ctx, count, lags)
        start = np.repeat(np.array(ctx)[:, 0], count)
        np.testing.assert_array_equal(raw["dest"], 1 - start)
        np.testing.assert_array_equal(raw["hit"], np.where(start == 1, 0.0, raw["wait"]))
        for state in range(2):
            observed = (raw["snapshots"][start == state] == 0).mean(0)
            expected = 0.9 + (0.1 - state) * np.exp(-10 * lags / 9)
            np.testing.assert_allclose(observed, expected, atol=0.009)

    def test_reject_malformed_reference(self):
        rates = REF["hazard"]("double", entries(2))
        for cuts, ids in [
            (np.ones(7), [0]),
            (np.full(8, -1.0), [1]),
            (np.full(8, np.nan), [1]),
            (np.ones(8), [-1]),
        ]:
            with self.assertRaises(ValueError):
                REF["draw"](np.random.default_rng(91), rates, cuts, ids)
