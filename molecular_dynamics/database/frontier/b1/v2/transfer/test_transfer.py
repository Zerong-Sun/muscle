"""Regression checks for the public B1 handoff. No model fit or simulation."""

import contextlib
import csv
import io
import json
import tempfile
import unittest
from pathlib import Path

import numpy as np
import transfer as t


class Guardrails(unittest.TestCase):
    def test_late_recovery_cannot_repair_first_loss(self):
        pairs = np.array([[3, 4], [9, 10]])
        flags = np.array([[1, 1], [1, 0], [1, 1], [1, 1], [1, 1]], bool)
        rec = t.trace(pairs, flags[0], flags, np.ones(len(flags), bool))
        self.assertTrue(t.group(pairs, flags[-3:].all(0)))
        self.assertEqual(rec["changes_01"], "10111")
        self.assertEqual((rec["last_intact_prefix_ps"], rec["first_loss_ps"]), (0.04, 0.08))
        self.assertTrue(rec["group_again_after_loss"])
        self.assertFalse(rec["right_censored"])

    def test_changing_group_even_if_every_frame_passes(self):
        pairs = np.array([[3, 4, 5], [9, 10, 11]])
        flags = np.array([[1, 1, 0], [0, 1, 1], [1, 1, 0]], bool)
        rec = t.trace(pairs, np.ones(3, bool), flags, np.ones(3, bool))
        self.assertEqual(rec["changes_01"], "111")
        self.assertEqual(rec["first_loss_ps"], 0.08)
        self.assertFalse(rec["right_censored"])

    def test_censored_prefix_never_manufactures_an_exit(self):
        pairs = np.array([[3, 4], [9, 10]])
        flags = np.ones((25, 2), bool)
        rec = t.trace(pairs, flags[0], flags, np.ones(len(flags), bool))
        self.assertFalse(rec["entry_observed"])
        self.assertTrue(rec["right_censored"])
        self.assertIsNone(rec["first_loss_ps"])
        self.assertEqual(rec["last_intact_prefix_ps"], 1.0)

    def test_promotions_or_wrong_clocks_fail(self):
        segment = t.pq.read_table(t.RUN / "segments.parquet").slice(0, 1).to_pylist()[0]
        t.validate_segment(segment)
        for key, value in (
            ("valid_time", True),
            ("valid_population", True),
            ("temperature_K", 300),
            ("time_unit", "ns"),
            ("save_interval_ps", 0.02),
            ("frame_steps", []),
        ):
            with self.subTest(key=key), self.assertRaises(ValueError):
                t.validate_segment({**segment, key: value})

    def test_shell_uses_minimum_image_and_oxygen_only(self):
        x = np.zeros((6, 3))
        x[0, 0] = 2.6
        x[3, 0] = 2.4
        nearby = t.water_shell(x, np.zeros((1, 3)), np.array([3.0, 3.0, 3.0]))
        self.assertEqual(nearby.tolist(), [[True], [False]])

    def test_public_replay(self):
        with tempfile.TemporaryDirectory() as scratch, contextlib.redirect_stdout(io.StringIO()):
            dest = Path(scratch) / "rerun"
            t.run(dest)
            with self.assertRaises(FileExistsError):
                t.run(dest)
            audit = json.loads((dest / "audit.json").read_text())
            self.assertEqual(
                audit["b2"]["outcome"], {"local_only": 15, "tail_only": 2, "not_reproduced": 19}
            )
            self.assertEqual(audit["b2"]["frames"], 2100)
            self.assertEqual([d["discordant"] for d in audit["c5"]], [70, 129])
            self.assertEqual([d["three_frame_hit"] for d in audit["c5"]], [5, 3])
            self.assertFalse(any(d["any_three_pairs"] for d in audit["c5"]))
            for name in ("water_launches.csv", "starts.csv"):
                with (dest / name).open() as f:
                    self.assertFalse(
                        any(row[k] != "False" for row in csv.DictReader(f) for k in t.MASK)
                    )
            golden = t.HERE / "results/2026-12-29/B1-transfer-001"
            archive = json.loads((golden / "audit.json").read_text())
            self.assertEqual(audit["inputs"], archive["inputs"])
            self.assertEqual(audit["code_sha256"], archive["code_sha256"])
            for name, h in archive["outputs"].items():
                self.assertEqual(t.sha(golden / name), h, name)
                if name != "costs.csv":
                    self.assertEqual(t.sha(dest / name), h, name)


if __name__ == "__main__":
    unittest.main()
