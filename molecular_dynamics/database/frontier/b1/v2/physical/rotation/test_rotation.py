"""Validate all frozen rotations, original baseline and pair decisions."""

import unittest

import check as m
import numpy as np

ARCHIVE = m.HERE / "results/2026-12-29/01"


class RotationTests(unittest.TestCase):
    def test_rigidity(self):
        xyz = np.random.default_rng(10).normal(size=(12, 50, 3))
        for r in m.locked():
            moved = m.rotate(xyz, r)
            np.testing.assert_allclose(moved.mean(1), xyz.mean(1), atol=1e-6)
            np.testing.assert_allclose(
                np.linalg.norm(moved[:, 1:] - moved[:, :-1], axis=-1),
                np.linalg.norm(xyz[:, 1:] - xyz[:, :-1], axis=-1),
                atol=1e-6,
            )

    def test_score_and_digest(self):
        a = m.s.read(ARCHIVE / "audit.json")
        for group, base in [("inputs", m.ROOT), ("outputs", ARCHIVE)]:
            for p, h in a[group].items():
                self.assertEqual(m.s.digest(base / p), h, p)
        table = m.rows(ARCHIVE / "summary.csv")
        self.assertEqual(len(table), 9)
        self.assertLess(float(table[0]["max_dq"]), 1e-10)
        self.assertTrue(any(float(row["max_batch_dq"]) > 0 for row in table))

    def test_pair_logic(self):
        xyz = m.rows(ARCHIVE / "frames.csv")
        self.assertEqual(len(xyz), 9 * 24 * 12)
        d = m.rows(ARCHIVE / "decisions.csv")
        self.assertEqual(len(d), 9 * 3 * 12)
        self.assertFalse(any(r["both_stayed_flip"] == "True" for r in d))
        self.assertEqual(
            [
                (r["rotation"], r["arm_b"], r["mode"])
                for r in d
                if r["both_terminal_core_flip"] == "True"
            ],
            [("5", "15", "arm"), ("5", "15", "batch")],
        )
        for rec in d:
            i = int(rec["rotation"]) * 288 + int(rec["arm_a"]) * 12
            field = {"batch": "q_batch", "arm": "q_arm", "fixed": "q_fixed_sasa"}[rec["mode"]]
            q = np.array([float(r[field]) for r in xyz[i : i + 24]]) * (2 * int(rec["side"]) - 1)
            self.assertEqual(np.all(q > 0.1), rec["both_stayed"] == "True")
            self.assertEqual(np.all(q[[11, 23]] >= 0.6), rec["both_terminal_core"] == "True")


if __name__ == "__main__":
    unittest.main()
