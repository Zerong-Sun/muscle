"""Small deterministic negative controls. Run from v1."""

import tempfile
import unittest
from pathlib import Path

import numpy as np
from collective_b2 import compressions, swept
from common import check, digest, stamp
from evaluate_b2 import sample_slot, slot_cost
from shortlist import changes, choose
from survival import displacement, group


class Checks(unittest.TestCase):
    def test_four_and_eight_use_endpoint(self):
        times = np.arange(20, 201, 20)
        np.testing.assert_array_equal(sample_slot(times, 100), [20, 40, 60, 80, 100])
        np.testing.assert_array_equal(sample_slot(times, 200), [40, 80, 120, 160, 200])
        with self.assertRaises(ValueError):
            sample_slot(times[:5], 200)

    def test_slots_do_not_reward_duplicates(self):
        flips = np.array([[1, 1, 0], [1, 0, 0], [0, 0, 1], [1, 1, 1]], bool)
        ids = choose([0], flips, np.array([1, 1, 1, 0], bool), 1, 2)
        self.assertEqual(ids, [0, 2, 1])
        p = dict(wall_s=6.0, steps=200, through_100_s=3.0, through_200_s=5.0)
        self.assertEqual(slot_cost(p, 100), 4.0)
        self.assertEqual(slot_cost(p, 200), 6.0)

    def test_jitter_and_swapped_pairs(self):
        x = np.zeros((4, 3))
        x[:, 0] = [0, 0.79, 1, 1.76]
        z = np.stack([x, x])
        z[:, 1, 0] = 0.81
        z[0, 3, 0] = 1.85
        ij = np.array([[0, 2], [1, 3]])
        self.assertTrue(changes(z, x, ij).any())
        self.assertFalse(changes(z, x, ij, 0.03).all(0).any())
        self.assertFalse(group(x, z, ij, np.array([False, True])))
        self.assertFalse(group(x, x, np.array([[0, 0], [2, 3]]), np.array([True, True])))

    def test_ignore_tail_and_remove_rigid_motion(self):
        rng = np.random.default_rng(88)
        x = rng.normal(size=(18, 3))
        y = x @ np.diag([-1.0, 1.0, -1.0]) + 1.0
        y[-3:] += 100.0
        self.assertLess(displacement(x, y)[1], 1e-10)

    def test_distant_clash_and_interpolated_intersection(self):
        x = np.array([[0.0, 0.0, 0.0], [1.0, 1.0, 0.0], [1.0, 0.0, 0.0]])
        y = x.copy()
        y[2, 0] = 0.10
        self.assertGreater(compressions(x, np.arange(3))(y)[1], 0.05)
        self.assertAlmostEqual(swept(x, x[::-1]), 0.0)

    def test_modified_lock_rejected(self):
        with tempfile.TemporaryDirectory() as tmp:
            p = Path(tmp) / "x"
            p.write_bytes(b"before")
            stamp({"x": digest(p)}, p.parent / "lock")
            p.write_bytes(b"after")
            with self.assertRaises(ValueError):
                check(p.parent / "lock")


if __name__ == "__main__":
    unittest.main()
