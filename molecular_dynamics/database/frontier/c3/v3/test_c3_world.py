"""Data generator checks use development streams exclusively."""

import unittest
from unittest.mock import patch

import c3_world as world
import numpy as np
from c3_shared import AGES
from design import EXTRA, LAGS, TEST, TRAIN
from numpy.testing import assert_allclose, assert_array_equal


class WorldTests(unittest.TestCase):
    def test_paired_laws_and_training(self):
        for family in ("triple", "memory"):
            strong, weak = family + "_strong", family + "_weak"
            ctx, rates, cuts = world.law(strong, 7, dev=True)
            ctx2, reduced, paired = world.law(weak, 7, dev=True)
            self.assertEqual(ctx, ctx2)
            assert_array_equal(cuts, paired)
            assert_array_equal(rates[:, 0], reduced[:, 0])
            assert_allclose(reduced[:, 1] - rates[:, 0], 0.2 * (rates[:, 1] - rates[:, 0]))
            points = np.sort(cuts.reshape(3, -1)[:, 0])
            self.assertTrue(np.all(points >= [0.65, 1.8, 2.65]))
            self.assertTrue(np.all(points <= [1.35, 2.2, 3.45]))
            assert_array_equal(np.ptp(cuts.reshape(3, -1), axis=1), 0)
            a = world.variants(strong, 7, dev=True)["n1536"]
            b = world.variants(weak, 7, dev=True)["n1536"]
            early = a["known"] & (a["duration"] < cuts[:, None])
            for k in a:
                assert_array_equal(a[k][early], b[k][early])

    def test_nested_records_and_shuffle(self):
        panels = world.variants("memory_strong", 19, dev=True)
        unmodified = panels["n1536"]
        for name, data in panels.items():
            n = int(name[1:]) if name.startswith("n") else TRAIN
            for key, values in data.items():
                self.assertEqual(values.shape, (24, n + EXTRA))
                assert_array_equal(values[:, n:], unmodified[key][:, TRAIN:])
                if name.startswith("n"):
                    assert_array_equal(values[:, :n], unmodified[key][:, :n])
            assert_array_equal(data["known"][:, :n], True)
            assert_array_equal(data["known"][:, n:], False)
            self.assertTrue(np.isin(data["duration"][data["dest"] < 0], [1, 10]).all())
        shuffle = panels["shuffle"]
        assert_array_equal(shuffle["duration"], unmodified["duration"])
        assert_array_equal(shuffle["dest"] < 0, unmodified["dest"] < 0)
        for x, y in zip(shuffle["dest"], unmodified["dest"], strict=True):
            assert_array_equal(np.sort(x), np.sort(y))
        self.assertGreater((shuffle["dest"] != unmodified["dest"]).sum(), 1000)
        weak = world.variants("memory_weak", 19, dev=True)
        self.assertEqual(set(weak), {"n96", "n384", "n1536"})

    def test_two_frame_readings_of_rapid_returns(self):
        # Both paths start in 0 and visit 1. The first returns before the first
        # fine tick and then moves to 2. The second returns only before a coarse tick.
        ctx, rates, cuts = world.law("triple_strong", 13, dev=True)
        events = [
            (np.array([0.019, 0.39]), np.array([0, 0])),
            (np.array([0.09, 1.0]), np.array([2, 1])),
            (np.array([1.0]), np.array([0])),
        ]
        with patch.object(world, "draw", side_effect=events):
            grids = world._frames(
                np.random.default_rng(112),
                ctx,
                rates,
                cuts,
                np.array([[0.021, 0.06]]),
                np.array([[1, 1]]),
                np.ones((1, 2)),
            )
        assert_allclose(grids["frame0.05"][0], [[0.125, 0.075]])
        assert_array_equal(grids["frame0.05"][1], [[2, 1]])
        assert_allclose(grids["frame0.5"][0], [[0.25, 1.0]])
        assert_array_equal(grids["frame0.5"][1], [[2, -1]])

    def test_nested_frames_do_not_invent_early_events(self):
        variants = world.variants("triple_strong", 7, dev=True)
        exact, fine, coarse = (variants[k] for k in ("n1536", "frame0.05", "frame0.5"))
        ok = exact["known"]
        seen = ok & (coarse["dest"] >= 0)
        self.assertTrue((fine["dest"][seen] >= 0).all())
        self.assertTrue((fine["duration"][seen] + 0.025 <= coarse["duration"][seen] + 0.25).all())
        for dt, frame in zip(world.FRAMES, (fine, coarse), strict=True):
            event = ok & (frame["dest"] >= 0)
            self.assertTrue((exact["dest"][event] >= 0).all())
            self.assertTrue((frame["duration"][event] + dt / 2 >= exact["duration"][event]).all())
            ticks = (frame["duration"][event] + dt / 2) / dt
            assert_allclose(ticks, np.rint(ticks))
            self.assertGreater(((frame["dest"] != exact["dest"]) & ok).sum(), 0)

    def test_indistinguishable_training_but_distinct_tails(self):
        a, b = (world.variants(w, 11, dev=True)["full"] for w in ("double", "outside"))
        for key in a:
            assert_array_equal(a[key], b[key])
        x, y = (world.validation(w, 11, "test", dev=True) for w in ("double", "outside"))
        for key in ("wait", "t1", "t3", "t8"):
            self.assertFalse(np.array_equal(x[key], y[key]))
        conditional = y["t8"][: 4 * TEST]
        self.assertAlmostEqual((conditional > 10).mean(), np.exp(-(7 + 3 * 5) / 9), delta=0.015)
        self.assertAlmostEqual((x["t8"][: 4 * TEST] > 10).mean(), np.exp(-10 / 9), delta=0.02)

    def test_conditional_launches_and_stage_isolation(self):
        name = "memory_strong"
        ctx, rates, cuts = world.law(name, 12, dev=True)
        x, y = (world.validation(name, 12, k, dev=True) for k in ("calibration", "test"))
        self.assertEqual(x["snapshots"].shape, (len(ctx) * TEST, len(LAGS)))
        for age in AGES:
            t, j = (f"t{age}", f"j{age}") if age else ("wait", "dest")
            self.assertFalse(np.array_equal(x[t], y[t]))
            self.assertEqual(x[t].shape, (TEST * len(ctx),))
            self.assertTrue((x[j] != np.repeat(np.array(ctx)[:, 0], TEST)).all())
            left = np.maximum(cuts - age, 0)
            a, b = rates.sum(axis=-1).T
            expected = np.exp(-a * np.minimum(left, 1) - b * np.maximum(1 - left, 0))
            assert_allclose((x[t].reshape(-1, TEST) > 1).mean(1), expected, atol=0.05)
        with self.assertRaises(ValueError):
            world.validation(name, 12, "train", dev=True)
        with self.assertRaises(ValueError):
            world.law("other", 0, dev=True)
