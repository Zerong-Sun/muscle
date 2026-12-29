"""Regression checks for nuisance motion, data isolation, symmetries and scoring."""

import json
import tempfile
import unittest
from pathlib import Path

import experiment
import fixtures
import modes
import numpy as np
import run
import score


class Pipeline(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.temp = tempfile.TemporaryDirectory()
        cls.addClassCleanup(cls.temp.cleanup)
        cls.root = Path(cls.temp.name)
        cls.obs = cls.root / "data"
        fixtures.prepare(cls.obs, development=True)
        cls.settings = json.loads(run.CONFIG.read_text())
        cls.panels = [data for _, _, data, _ in run.simulated(cls.obs / "observations.npz")]

    def test_held_out_cannot_move_centers_or_weights(self):
        data = self.panels[0]
        modified = {key: value.copy() for key, value in data.items()}
        for x in modified.values():
            x[2:] = 100
        baseline = experiment.condition(data, self.settings)[0]
        alternative, _, _, failed, _ = experiment.condition(modified, self.settings)
        self.assertEqual(baseline["model"], alternative["model"])
        self.assertIn("primary", failed)

    def test_shuffle_preserves_whole_frame_multiset(self):
        for feature in ("geometry", "contacts"):
            for a, b in zip(self.panels[0][feature], self.panels[1][feature], strict=True):
                self.assertEqual(sorted(map(tuple, a)), sorted(map(tuple, b)))
        original, shuffled = (experiment.condition(d, self.settings) for d in self.panels[:2])
        self.assertFalse(original[3] or original[4])
        self.assertIn("low_memory", shuffled[1][0]["failures"])

    def test_terminal_motion_fails_contact_check(self):
        _, reports, _, failed, unstable = experiment.condition(self.panels[6], self.settings)
        self.assertTrue(reports[0]["passed"])
        self.assertIn("contacts", failed)
        self.assertIn("contacts", unstable)

    def test_sign_is_global_and_empty_not_a_match(self):
        x = np.array([[0, 1], [0, 1]])
        self.assertEqual(modes.overlap(x, 1 - x), 1)
        self.assertAlmostEqual(modes.overlap(x, np.array([[1, 0], [0, 1]])), 1 / 3)
        self.assertEqual(modes.overlap(x * 0, x * 0), 0)

    def test_static_or_corrupt_input(self):
        x = np.zeros((3, 16, 4))
        self.assertIsNone(modes.fit(x, "tica", 2, 4, 0.001))
        x[2, 0, 2] = np.nan
        with self.assertRaises(ValueError):
            modes.fit(x, "tica", 2, 4, 0.001)
        self.assertIsNone(modes.autocorrelation(np.ones(20), 4))

    def test_tampering_and_overwrite_are_rejected(self):
        fake = self.root / "fake"
        fake.mkdir()
        (fake / "freeze.json").write_text(json.dumps({"files": {"states.json": "old"}}))
        (fake / "states.json").write_text("{}")
        with self.assertRaisesRegex(ValueError, "unfrozen"):
            score.score(fake, self.root / "absent-key")
        with self.assertRaises(FileExistsError):
            run.run(fake, None)


if __name__ == "__main__":
    unittest.main()
