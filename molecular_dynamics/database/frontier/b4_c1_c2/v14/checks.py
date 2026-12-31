"""Pure CPU archive replay. No H5, MDTraj or OpenMM required."""

import csv
import tempfile
import unittest
from pathlib import Path

import assess as a
import coordinates as c
import diagnose
import numpy as np
import quality as q


class NumericalTests(unittest.TestCase):
    def test_topology_and_tree(self):
        self.assertEqual((len(c.ZMAT), len(c.CHIRAL), len(c.PEPTIDE)), (649, 44, 49))
        known = set(np.r_[c.N, c.CA, c.C])
        for atom, p, j, k in c.ZMAT:
            self.assertTrue({p, j, k} <= known)
            self.assertIn(atom, c.ADJ[p])
            self.assertNotIn(atom, known)
            known.add(atom)
        self.assertEqual(known, set(range(799)))

    def test_endpoint_and_seed(self):
        with np.load(c.OUT / "bridges.npz") as z:
            x = c.internal(z["conditions"])
            np.testing.assert_allclose(x, z["seed"], atol=2e-6)
            np.testing.assert_array_equal(x[:, 0], z["conditions"][:, 0])
            pair = np.repeat(z["conditions"][:1, :1], 2, axis=1)
            ans = c.internal(pair)
            np.testing.assert_allclose(ans[0], np.repeat(pair[0, :1], 5, axis=0), atol=2e-6)

    def test_gradient(self):
        with np.load(c.OUT / "bridges.npz") as z:
            problem = c.Projection(z["conditions"][:, 0].astype(float))
            x = z["seed"][0, 2].astype(float)
        y = x.copy()
        # Activate the signed-volume penalty for an independent derivative check.
        a = c.CHIRAL[0]
        y[a[3]] = 2 * x[a[1]] - x[a[3]]
        vec = np.random.default_rng(3120).normal(size=y.shape)
        _, g = problem.objective(y, x)
        eps = 1.0e-7
        slope = (
            problem.objective(y + eps * vec, x)[0] - problem.objective(y - eps * vec, x)[0]
        ) / (2 * eps)
        np.testing.assert_allclose(slope, g @ vec.ravel(), atol=2e-6, rtol=1e-5)

    def test_reflection_and_clash(self):
        x = q.xyz(c.OUT, 0, 0)
        self.assertEqual(q.inspect(x)["geometry_ok"], 1)
        self.assertEqual(q.inspect(-x)["ca_flips"], 44)
        y = x.copy()
        y[c.CA[-1]] = x[c.CA[0]]
        self.assertGreater(q.inspect(y)["clashes"], 0)
        self.assertFalse(q.inspect(y)["geometry_ok"])
        with self.assertRaises(ValueError):
            q.xyz(c.OUT, 1, 2, -1, 3)

    def test_cases(self):
        bad = dict(
            ca_flips=1, geometry_ok=0, ha_flips=0, omega_nonplanar=0, near_022=0, thr_cb_flips=0
        )
        self.assertEqual(a.combine([bad], True, True)["accepted"], 0)
        good = dict(bad, ca_flips=0, geometry_ok=1)
        self.assertEqual(a.combine([good], True, True)["accepted"], 1)
        self.assertEqual(a.combine([good], True, False)["accepted"], 0)
        self.assertEqual(a.combine([good], False, True)["accepted"], 0)


class ArchiveTests(unittest.TestCase):
    def assert_rows(self, old, fresh):
        with old.open() as x, fresh.open() as y:
            for aa, bb in zip(csv.reader(x), csv.reader(y), strict=True):
                for m, n in zip(aa, bb, strict=True):
                    if m != n:
                        np.testing.assert_allclose(float(m), float(n), atol=2e-7, rtol=1.0e-6)

    def replay(self, out):
        tab = out / "analysis"
        decision = a.read(tab / "decision.json")
        self.assertIsNone(decision["speed"])
        for k, d in decision["files"].items():
            self.assertEqual(d, a.run.digest(tab / k))
        for k, d in decision["scripts"].items():
            self.assertEqual(d, a.run.digest(c.HERE / k))
        with tempfile.TemporaryDirectory(dir=c.HERE) as tmp:
            dest = Path(tmp)
            _, rows = a.replay(out, tab, dest)
            diagnose.inspect(out, dest)
            for path in dest.glob("*.csv"):
                self.assert_rows((tab if (tab / path.name).exists() else out) / path.name, path)
            for key, v in decision["summary"].items():
                self.assertEqual(v, sum(row[key] for row in rows))
        with (tab / "interface.csv").open() as stream:
            ledger = list(csv.DictReader(stream))
        self.assertEqual(len(ledger), 520)
        for row in ledger[::29]:
            pos = q.get(out, row)
            self.assertEqual(pos.shape, (799, 3))
            self.assertEqual(q.inspect(pos)["geometry_ok"], int(row["geometry_ok"]))

    def test_v14(self):
        self.replay(c.OUT)

    def test_v14b(self):
        self.replay(c.OUT.with_name("V14b"))


if __name__ == "__main__":
    unittest.main()
