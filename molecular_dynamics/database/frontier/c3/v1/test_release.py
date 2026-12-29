"""Consumer-level checks, including degraded and rejected responses."""

import json
import tempfile
import unittest
from pathlib import Path

import numpy as np
from kernel import advance
from score import check_freeze
from simulate import simulate
from storage import ARCHIVE


class ReleaseTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.doc = json.loads((ARCHIVE / "kernel.json").read_text())
        cls.start = (0, 1, -1, 0)

    def test_forward_path(self):
        for case, name in zip(
            ("double", "triple", "memory"), ("ctmc", "semi", "history"), strict=True
        ):
            y = simulate(self.doc, case, self.start, age=1.5, steps=8)
            self.assertEqual(y["model"], name)
            self.assertFalse(y["valid_physical_time"])
            previous, total = None, 0
            for row in y["events"]:
                self.assertNotEqual(row["entry"][0], row["next_state"])
                self.assertGreater(row["waiting_time"], 0)
                total += row["waiting_time"]
                self.assertEqual(row["elapsed"], total)
                if previous is not None:
                    self.assertEqual(
                        row["entry"][:2], [previous["next_state"], previous["entry"][0]]
                    )
                    self.assertEqual(row["age"], 0.0)
                previous = row

    def test_exit_only_or_abstain(self):
        y = simulate(self.doc, "double", self.start, age=0, model="fast")
        self.assertEqual(y["next_state"], 1)
        self.assertIsNone(y["waiting_time"])
        self.assertNotIn("rates", self.doc["systems"]["double"]["models"]["fast"])
        for case, entry, age, kwargs in [
            ("double", self.start, 1, {"model": "fast"}),
            ("memory", self.start, 0, {"model": "semi"}),
            ("memory", self.start, 0, {"unit": "ns"}),
            ("memory", self.start, None, {}),
            ("memory", self.start, 11, {}),
            ("memory", (0, 0, 1, 0), 0, {}),
            ("unknown", self.start, 0, {}),
        ]:
            y = simulate(self.doc, case, entry, age, **kwargs)
            self.assertEqual(y["mode"], "abstain")
            self.assertIsNone(y["next_state"])
            self.assertIsNone(y["waiting_time"])

    def test_bounds(self):
        rates = np.array(self.doc["systems"]["double"]["models"]["ctmc"]["rates"][0])
        for idx, age, lag in [(-1, 0.0, 1), (0, -1.0, 1), (0, 0.0, 3)]:
            with self.assertRaises(ValueError):
                advance(np.random.default_rng(), rates, np.array([idx]), np.array([age]), 2, [lag])

    def test_modified_prediction_is_rejected(self):
        with tempfile.TemporaryDirectory() as temp:
            base = Path(temp)
            (base / "freeze.json").write_bytes((ARCHIVE / "freeze.json").read_bytes())
            (base / "double_frozen.npz").write_bytes(b"modified")
            with self.assertRaisesRegex(ValueError, "frozen file changed"):
                check_freeze(base)
