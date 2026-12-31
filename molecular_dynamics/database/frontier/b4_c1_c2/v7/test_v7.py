"""Offline, independent reconstruction of all V7 tabular data."""

import csv
import sys
import tempfile
import unittest
from importlib import import_module
from pathlib import Path
from unittest.mock import patch

import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE / "results/2026-12-30/V7"
with patch.dict(sys.modules), patch.object(sys, "path", sys.path.copy()):
    for name in ("common", "evaluate", "stress", "modes", "visits"):
        sys.modules.pop(name, None)
    sys.path.insert(0, str(HERE))
    e = import_module("evaluate")
    s = import_module("stress")


class V7Tests(unittest.TestCase):
    def test_no_reflection(self):
        x = np.random.default_rng(15).normal(size=(50, 3))
        self.assertLess(e.distances(x, x + 1), 1e-12)
        self.assertGreater(e.distances(x, -x), 0.2)

    def test_chirality(self):
        x = np.load(OUT / "bridges.npz")["raw"]
        self.assertFalse(e.chirality(x).any())
        self.assertTrue((e.chirality(-x) > 0).all())

    def test_core_check(self):
        x = np.array(
            [
                [-1, 0.5, 0.5, 0.7, 0.8, 0.6],
                [1, 0.6, 0.1, 0.6, 0.8, 0.7],
                [1, -0.6, -0.7, -0.8, 0.1, 0.8],
            ]
        )
        ok, hit = e.classify(x, 1)
        np.testing.assert_array_equal(ok, [1, 0, 0])
        np.testing.assert_array_equal(hit, [0, 0, 1])

    def test_dwell(self):
        q = e.projection()[2:]
        spans, _, switch = e.heldout(q)
        self.assertEqual([x["dwell"] for x in spans], [12, 8, 45, 25])
        self.assertTrue(
            all(r["negative_to_positive"] and r["positive_to_negative"] for r in switch)
        )

    def test_release(self):
        d = e.c.read(OUT / "analysis/decision.json")
        for name, sha in d["files"].items():
            self.assertEqual(e.c.digest(OUT / "analysis" / name), sha)
        for name, sha in d["scripts"].items():
            path = HERE / name if (HERE / name).exists() else e.c.B / name
            self.assertEqual(e.c.digest(path), sha)
        self.assertIsNone(d["speed"])
        self.assertFalse(d["kinetic_validity"])
        self.assertFalse(d["equilibrium_validity"])
        a = e.c.read(OUT / "stress/cost.json")
        self.assertEqual(e.c.digest(HERE / "stress.py"), a["script"])
        self.assertEqual(e.c.digest(OUT / "stress/rotation.npz"), a["archive"])

    def test_replay(self):
        with tempfile.TemporaryDirectory(dir=HERE) as tmp:
            p = Path(tmp)
            rows = e.analyze(OUT, OUT / "analysis/reference.npz", p)
            self.assertEqual(sum(r["pair_ok"] for r in rows), 7)
            s.audit(OUT, OUT / "stress", p)
            for name in p.glob("*.csv"):
                old = OUT / "analysis" / name.name
                if not old.exists():
                    old = OUT / "stress" / name.name
                with name.open() as x, old.open() as y:
                    for a, b in zip(csv.reader(x), csv.reader(y), strict=True):
                        for v, w in zip(a, b, strict=True):
                            if v != w:
                                np.testing.assert_allclose(
                                    float(v), float(w), atol=1.0e-8, rtol=1.0e-6
                                )


if __name__ == "__main__":
    unittest.main()
