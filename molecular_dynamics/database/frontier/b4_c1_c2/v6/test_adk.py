"""Offline validation with no OpenMM import or access to the simulation GPU."""

import csv
import importlib
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np

HERE = Path(__file__).resolve().parent
with patch.dict(sys.modules), patch.object(sys, "path", [str(HERE), *sys.path]):
    for key in ("evaluate", "generate", "run"):
        sys.modules.pop(key, None)
    e = importlib.import_module("evaluate")
    r, g = e.r, e.g


class AdK(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.a = e.ca_structure(HERE / "input/4AKE.pdb")
        cls.b = e.ca_structure(HERE / "input/1AKE.pdb")
        cls.geo = e.Geometry(cls.a, cls.b)

    def test_closed_and_open(self):
        self.assertEqual(int(self.geo.mask.sum()), 27)
        self.assertFalse(self.geo.measure(self.a)["closed"])
        self.assertTrue(self.geo.measure(self.b)["closed"])
        self.assertAlmostEqual(self.geo.measure(self.b)["contact"], 1.0)
        self.assertTrue(self.geo.measure(self.b[:, [1, 2, 0]] + 7.0)["closed"])
        self.assertFalse(self.geo.measure(-self.b)["closed"])

    def test_measure_gradient(self):
        h = 1.0e-5
        n = np.random.default_rng(6).normal(size=self.a.shape)
        fd = (g.collective(self.a + h * n)[0] - g.collective(self.a - h * n)[0]) / (2 * h)
        np.testing.assert_allclose(g.collective(self.a)[1] @ n.ravel(), fd, atol=1e-9)

    def test_design_weight(self):
        y = np.array([-0.9, 0.3, 1.2, 3.5] * 3)
        _, q = g.lottery(y)
        self.assertGreaterEqual(q.min(), 0.125)
        np.testing.assert_allclose(q.reshape(3, 4).sum(1), 1.0)
        self.assertAlmostEqual(np.sum(q * y / (4 * q)) / 3, y.mean())
        self.assertTrue(e.ordered([[0, 0], [0.55, 0.29], [0.5, 0.5]]))
        self.assertFalse(e.ordered([[0, 0], [0.55, 0.29], [0.3, 0.5]]))

    def test_stereo(self):
        with np.load(r.OUT / "initial.npz") as d:
            x = d["x"]
        ids = e.chirality_indices(r.OUT / "initial.pdb")
        np.testing.assert_array_equal(e.signs(x, ids), -e.signs(-x, ids))
        self.assertGreater(len(ids), 180)

    def test_replay(self):
        old = r.OUT.parent / "Analysis"
        with tempfile.TemporaryDirectory() as td:
            new = Path(td) / "scores"
            e.evaluate(r.OUT, new, old)
            self.assertEqual(r.read(new / "decision.json"), r.read(old / "decision.json"))
            for p in old.glob("*.csv"):

                def read(path):
                    with path.open() as f:
                        return list(csv.DictReader(f))

                for a, b in zip(read(p), read(new / p.name), strict=True):
                    for k, v in a.items():
                        if v != b[k]:
                            self.assertAlmostEqual(float(v), float(b[k]), places=8)


if __name__ == "__main__":
    unittest.main()
