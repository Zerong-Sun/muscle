"""Recompute the guarded and paired observations without OpenMM, MDTraj or HDF5."""

import csv
import sys
import tempfile
import unittest
from importlib import import_module
from pathlib import Path
from unittest.mock import patch

import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE / "results/2026-12-30/V12"
with patch.dict(sys.modules), patch.object(sys, "path", sys.path.copy()):
    for key in [
        "review",
        "compare",
        "guard",
        "local_frames",
        "common",
        "evaluate",
        "modes",
        "visits",
        "stress",
    ]:
        sys.modules.pop(key, None)
    sys.path.insert(0, str(HERE))
    a = import_module("compare")


class GuardedTests(unittest.TestCase):
    def test_sites(self):
        centers = a.guard.centers(a.c.lines)
        self.assertEqual(len(centers), 44)
        self.assertEqual(len(set(row[0][1] for row in centers)), 44)
        self.assertTrue(all(s == 1.0 for _, s in centers))
        self.assertEqual(0.5 * a.guard.K * a.guard.LIMIT**2, 5625.0)

    def test_ledgers(self):
        d = a.c.read(OUT / "analysis/decision.json")
        self.assertIsNone(d["speed"])
        self.assertEqual(d["program"], a.c.digest(a.guard.V9 / "review.py"))
        for file, value in d["files"].items():
            self.assertEqual(a.c.digest(OUT / "analysis" / file), value)
        self.assertEqual(
            a.c.read(OUT / "paired/difference.json")["program"], a.c.digest(HERE / "compare.py")
        )

    def test_matched_replay(self):
        with tempfile.TemporaryDirectory(dir=HERE) as tmp:
            dest = Path(tmp)
            a.r.check(OUT, OUT / "analysis", dest)
            result = a.compare(OUT, dest)
            self.assertEqual(result["delta_s"], a.c.read(OUT / "paired/difference.json")["delta_s"])
            for file in dest.glob("*.csv"):
                parent = "paired" if file.name in ("paired.csv", "timing.csv") else "analysis"
                with file.open() as x, (OUT / parent / file.name).open() as y:
                    for first, second in zip(csv.reader(x), csv.reader(y), strict=True):
                        for u, v in zip(first, second, strict=True):
                            if u != v:
                                np.testing.assert_allclose(float(u), float(v), rtol=1e-6, atol=1e-8)


if __name__ == "__main__":
    unittest.main()
