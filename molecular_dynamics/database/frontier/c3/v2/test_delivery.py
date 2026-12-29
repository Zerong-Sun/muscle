"""Public simulator, input isolation, control cases, and release-gate checks."""

import json
import tempfile
import unittest
from pathlib import Path
from runpy import run_path

import numpy as np
from blind import observed
from design import ARCHIVE, HERE
from judge import choose, inspect

from archive import sha

simulate = run_path(str(HERE / "simulate.py"))["simulate"]


class DeliveryTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.doc = json.loads((ARCHIVE / "kernel.json").read_text())
        cls.entry = [0, 1, -1, 0]

    def test_no_truth_in_training_packet(self):
        with tempfile.TemporaryDirectory() as temp:
            path = Path(temp) / "fake.npz"
            np.savez(path, duration=[], dest=[], known=[], truth=[2.0])
            with self.assertRaisesRegex(ValueError, "undeclared"):
                observed(path, dict(sha256=sha(path)))

    def test_reject_changed_lock(self):
        with tempfile.TemporaryDirectory() as temp:
            path = Path(temp)
            for f in (
                "freeze.json",
                "tasks.json",
                "design.json",
                "private.json",
                "predictions.json",
            ):
                (path / f).write_bytes((ARCHIVE / f).read_bytes())
            (path / "tasks.json").write_text("{}")
            with self.assertRaisesRegex(ValueError, "modified"):
                inspect(path)

    def test_ambiguous_worlds_have_same_inputs(self):
        for x, y in zip(
            self.doc["systems"]["null"]["trials"],
            self.doc["systems"]["outside"]["trials"],
            strict=True,
        ):
            self.assertEqual(x["id"], y["id"])
            self.assertNotIn("rates", y)
            self.assertNotIn("cuts", y)
        output = simulate(self.doc, "outside", 0, self.entry, 0)
        self.assertEqual(output["next_state"], 1)
        self.assertIsNone(output["waiting_time"])
        self.assertEqual(simulate(self.doc, "outside", 0, self.entry, 1)["mode"], "abstain")

    def test_error_policy(self):
        self.assertEqual(choose(["cif"]), "exit_only")
        self.assertEqual(choose(["exit_tv", "cif"]), "abstain")
        self.assertEqual(choose(["history_gap"]), "abstain")
        for case, rep, age, unit in [
            ("null", -1, 0, "synthetic_time"),
            ("unknown", 0, 0, "synthetic_time"),
            ("null", 0, None, "synthetic_time"),
            ("null", 0, 0, "ps"),
        ]:
            reply = simulate(self.doc, case, rep, self.entry, age, unit=unit)
            self.assertEqual(reply["mode"], "abstain")

    def test_path_keeps_one_repeat(self):
        y = simulate(self.doc, "memory_mixed", 0, self.entry, 1.3, steps=12)
        self.assertFalse(y["valid_physical_time"])
        item = self.doc["systems"]["memory_mixed"]
        expected = item["trials"][0]
        self.assertEqual(y["id"], expected["id"])
        for i, row in enumerate(y["events"]):
            k = item["contexts"].index(row["entry"])
            self.assertEqual(row["estimated_cut"], expected["cuts"][k])
            self.assertGreater(row["waiting_time"], 0)
            self.assertEqual(row["age"], 0 if i else 1.3)
            if i:
                last = y["events"][i - 1]
                self.assertEqual(row["entry"][:2], [last["next_state"], last["entry"][0]])
