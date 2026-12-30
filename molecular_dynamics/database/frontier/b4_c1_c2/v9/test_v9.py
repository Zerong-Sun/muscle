"""No GPU, HDF5 or MDTraj needed for V9 table replay."""

import csv
import sys
import tempfile
import unittest
from importlib import import_module
from pathlib import Path
from unittest.mock import patch

import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE / "results/2026-12-30/V9"
with patch.dict(sys.modules), patch.object(sys, "path", sys.path.copy()):
    for name in ["review", "common", "evaluate", "stress", "local_frames", "modes", "visits"]:
        sys.modules.pop(name, None)
    sys.path.insert(0, str(HERE))
    r = import_module("review")


class V9Tests(unittest.TestCase):
    def test_frame(self):
        x = np.array([[[1.0, 0, 0], [0, 0, 0], [0, 1, 0]]])
        m = r.lf.frame(x, 0, 1, 2)
        np.testing.assert_allclose(m[0], np.eye(3))
        with self.assertRaises(ValueError):
            r.lf.frame(x, 0, 1, 0)

    def test_twist(self):
        x = np.array([[[1.0, 0, 0], [0, 0, 1]]])
        r.lf.twist(x, x[:, 1], np.array([np.pi / 2]), [0])
        np.testing.assert_allclose(x[0], [[0, 1, 0], [0, 0, 1]], atol=1.0e-12)

    def test_same_endpoints(self):
        old, raw, d, xyz, logs = r.load(OUT)
        np.testing.assert_array_equal(raw[:, [0, 4]], old[:, [0, 4]])
        self.assertTrue(np.all(np.max(abs(raw[:, 1:-1] - old[:, 1:-1]), axis=(-2, -1)) > 0))
        self.assertFalse(r.e.chirality(raw).any())
        self.assertEqual(len(set(x["thermostat_seed"] for x in logs)), 80)
        self.assertEqual(int(r.e.chirality(xyz[:, :, :, 0]).sum()), 10)

    def test_release(self):
        model = r.c.read(OUT / "analysis/decision.json")
        self.assertIsNone(model["speed"])
        self.assertEqual(r.c.digest(HERE / "review.py"), model["program"])
        for name, value in model["files"].items():
            self.assertEqual(r.c.digest(OUT / "analysis" / name), value)

    def test_replay(self):
        with tempfile.TemporaryDirectory(dir=HERE) as tmp:
            dest = Path(tmp)
            _, rows = r.check(OUT, OUT / "analysis", dest)
            self.assertEqual([x["path"] for x in rows if x["accepted"]], [1, 5, 7])
            for file in dest.glob("*.csv"):
                with file.open() as a, (OUT / "analysis" / file.name).open() as b:
                    for x, y in zip(csv.reader(a), csv.reader(b), strict=True):
                        for f, g in zip(x, y, strict=True):
                            if f != g:
                                np.testing.assert_allclose(float(f), float(g), atol=1e-8, rtol=1e-6)


if __name__ == "__main__":
    unittest.main()
