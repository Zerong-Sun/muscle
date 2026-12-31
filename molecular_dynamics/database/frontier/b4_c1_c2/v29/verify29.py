"""Numerical checks and independent accounting of every node and pool."""

import json
import tempfile
import unittest
from pathlib import Path

import bound29 as bound
import generate29 as gen
import numpy as np
import report29
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import shortest_path

OUT = gen.HERE / "results"


def read(path):
    return json.loads(path.read_text())


class Verification(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.chains = {domain: gen.chain(domain) for domain in gen.DOMAINS}

    def test_receipts(self):
        for name in ("protocol.sha256", "bounds.sha256"):
            for line in (gen.HERE / name).read_text().splitlines():
                sha, path = line.split()
                self.assertEqual(gen.digest(gen.HERE / path), sha)
        for domain, c in self.chains.items():
            means, local, metadata = gen.fit(domain, c)
            for prefix in (OUT, OUT / "control"):
                root = prefix / domain
                receipt = read(root / "pool.json")
                geometry = read(root / "geometry.json")
                self.assertEqual(geometry["source"], metadata["source"])
                self.assertEqual(receipt["files_sha"], gen.digest(gen.HERE / "protocol.sha256"))
                self.assertAlmostEqual(
                    receipt["total_s"],
                    sum(
                        receipt[k]
                        for k in [
                            "prepare_s",
                            "generation_s",
                            "screen_s",
                            "archive_other_s",
                            "correction_s",
                        ]
                    ),
                )
                with np.load(root / "pool.npz") as p, np.load(root / "paths.npz") as z:
                    np.testing.assert_allclose(z["means"], means, atol=1e-10)
                    np.testing.assert_allclose(z["local"], local, atol=1e-10)
                    np.testing.assert_array_equal(p["starts"], z["paths"][:, -1])
                    np.testing.assert_array_equal(
                        p["ids"], 4 * (p["target"] < 0) + 2 * p["blend"] + p["strength"]
                    )
                    self.assertEqual(receipt["selected"], np.flatnonzero(p["valid"]).tolist())

    def test_exclusions_include_disulfides(self):
        for c in self.chains.values():
            n = len(c.x)
            bonds = c.base.bonds
            graph = csr_matrix((np.ones(len(bonds)), bonds.T), shape=(n, n))
            d = shortest_path(graph, directed=False, unweighted=True)
            np.testing.assert_array_equal(c.non14, d >= 4)
            np.testing.assert_array_equal(c.base.allow, d >= 3)

    def test_projection_jacobian(self):
        rng = np.random.default_rng(121)
        h = 1.0e-6
        for c in self.chains.values():
            q = rng.normal(0, 0.03, c.n)
            v = rng.normal(size=c.n)
            high = c.residual(c.map(q + h * v))
            low = c.residual(c.map(q - h * v))
            np.testing.assert_allclose(
                (high - low) / (2 * h), c.jacobian(c.map(q)) @ v, atol=1.0e-7
            )

    def test_loss_gradient(self):
        rng = np.random.default_rng(193)
        h = 2.0e-7
        for c in self.chains.values():
            q = rng.normal(0, 0.01, c.n)
            v = rng.normal(size=c.n)
            v /= np.linalg.norm(v)
            args = (c, c.x[c.ca], np.array([0.7, 0.69, 0.72]), np.zeros(c.n))
            numeric = (gen.objective(q + h * v, *args)[0] - gen.objective(q - h * v, *args)[0]) / (
                2 * h
            )
            np.testing.assert_allclose(
                numeric, gen.objective(q, *args)[1] @ v, rtol=1.0e-6, atol=1.0e-5
            )

    def test_all_240_nodes(self):
        for domain, c in self.chains.items():
            for prefix in (OUT, OUT / "control"):
                root = prefix / domain
                rows = read(root / "geometry.json")["rows"]
                with np.load(root / "paths.npz") as z:
                    self.assertEqual(z["paths"].shape[:2], (8, 5))
                    for x, q, row in zip(z["paths"], z["angles"], rows, strict=True):
                        valid = True
                        for node, angle, record in zip(x, q, row["nodes"], strict=True):
                            np.testing.assert_allclose(c.map(angle), node, atol=1e-11, rtol=0)
                            now = c.check(node)
                            for k in ("ok", "h_h", "h_heavy", "flips", "clashes", "heavy_bad"):
                                self.assertEqual(now[k], record[k])
                            valid = valid and now["ok"]
                        self.assertEqual(valid, row["valid"])

    def test_enclosure_and_full_rotations(self):
        c = self.chains[bound.DOMAIN]
        a, b, axes = bound.support(c)
        rng = np.random.default_rng(886)
        q = rng.uniform(-0.2, 0.2, (80, c.n))
        center = q[:, axes]
        radius = np.full_like(center, 0.2)
        d, error = bound.enclosure(c, center, radius)
        for i, t in enumerate(q):
            x = c.map(t)
            self.assertAlmostEqual(d[i], np.linalg.norm(x[a] - x[b]), places=10)
            t[axes] += rng.uniform(-0.2, 0.2, len(axes))
            y = c.map(t)
            self.assertLessEqual(abs(d[i] - np.linalg.norm(y[a] - y[b])), sum(error[i]))

    def test_audit_and_bounds(self):
        with tempfile.TemporaryDirectory(dir=gen.HERE) as tmp:
            file = Path(tmp) / "interval.json"
            bound.run(file)
            result = read(file)
            self.assertEqual(result["volume_pruned"], 1.0)
            self.assertEqual(result["possible"], 0)
            self.assertAlmostEqual(result["lower_nm"], read(OUT / "bound.json")["lower_nm"])
            self.assertGreater(result["lower_nm"], 0.83)
            folder = Path(tmp) / "analysis"
            report29.report(OUT, folder)
            for name in ("cases.csv", "summary.csv"):
                a = np.genfromtxt(folder / name, delimiter=",", skip_header=1)
                b = np.genfromtxt(OUT / "analysis" / name, delimiter=",", skip_header=1)
                np.testing.assert_allclose(a, b, atol=1e-10, rtol=1e-10, equal_nan=True)


if __name__ == "__main__":
    unittest.main()
