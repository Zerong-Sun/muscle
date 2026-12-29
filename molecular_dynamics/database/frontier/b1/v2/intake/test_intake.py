"""Checks only v1 replays and refusal cases, no synthetic blind success."""

import json
import tempfile
import unittest
from pathlib import Path

import intake as it
import numpy as np


class IntakeTest(unittest.TestCase):
    def test_replay(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp) / "replay"
            result = it.run(out)
            self.assertEqual(result["additional_runs"], 0)
            self.assertFalse(result["release"])
            self.assertEqual([r["passes_all"] for r in result["results"]], [False, False])
            for t in it.fw.TEMPS:
                self.assertEqual(len(it.fw.table(out / f"{t}-variants.csv")), 13)
            with self.assertRaises(FileExistsError):
                it.run(out)

    def test_recorded_source_and_outputs(self):
        base = it.BASE / "results/2026-12-29/01-v1-replay"
        result = it.fw.read(base / "run.json")
        self.assertEqual(result["mode"], "v1_raw_replay")
        self.assertEqual(result["additional_runs"], 0)
        self.assertEqual(result["code"], it.f.checksum(it.BASE / "intake.py"))
        self.assertEqual(result["old_frames_checked"], 11140)
        for filename, sha in result["files"].items():
            self.assertEqual(it.f.checksum(base / filename), sha)

    def test_duplicate_shapes(self):
        ca = np.random.default_rng(42).normal(size=(12, 8, 3))
        x = it.distances(ca)
        it.reject_copies(x, {})
        for repeated in (np.vstack([x, x[5]]), np.vstack([x[:5], x[2:7]])):
            with self.assertRaisesRegex(ValueError, "repeat"):
                it.reject_copies(repeated, {})
        moved = ca[::-1, :, [1, 2, 0]] + 60.0
        with self.assertRaisesRegex(ValueError, "overlap"):
            it.reject_copies(it.distances(moved), {"previous": x})

    def test_short_or_mixed_clock(self):
        with tempfile.TemporaryDirectory() as tmp:
            p = Path(tmp) / "bad.npz"
            for n, step, temp in [(399, 1000, 320), (400, 1, 320), (400, 1000, 348)]:
                np.savez_compressed(
                    p,
                    coords=np.zeros((n, 799, 3), np.float32),
                    time_ps=np.arange(n) * step,
                    temperature_K=temp,
                )
                with self.assertRaises(ValueError):
                    it.load_run(p, 320)

    def test_no_source(self):
        with tempfile.TemporaryDirectory() as tmp:
            p = Path(tmp)
            (p / "manifest.json").write_text("{}")
            (p / "review.json").write_text(json.dumps(dict(manifest_sha256="stale")))
            with self.assertRaisesRegex(ValueError, "review"):
                it.read_submission(p)
            with self.assertRaisesRegex(ValueError, "reference required"):
                it.run(p / "failed", submission=p)
            self.assertEqual(it.fw.read(p / "failed/run.json")["status"], "rejected")

    def test_insufficient_or_reused_run(self):
        with self.assertRaisesRegex(ValueError, "three"):
            it.unique_fields([{}, {}])
        with self.assertRaisesRegex(ValueError, "reused"):
            it.unique_fields([dict(run_id="repeat")] * 3)


if __name__ == "__main__":
    unittest.main()
