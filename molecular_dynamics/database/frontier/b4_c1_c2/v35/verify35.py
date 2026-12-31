"""Replay the full archive, including discarded collision cases and seed rankings."""

import json
import tempfile
import unittest
from pathlib import Path

import generate35 as g
import inspect35
import numpy as np

P = g.HERE / "results" / g.DOMAIN


class ClosureTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.c = g.build()
        cls.meta = json.loads((P / "pool.json").read_text())
        cls.geo = json.loads((P / "geometry.json").read_text())

    def test_sources(self):
        for line in (g.HERE / "protocol.sha256").read_text().splitlines():
            sha, path = line.split()
            self.assertEqual(g.gen.digest(g.HERE / path), sha)
        for name, field in [
            ("pool.npz", "sha256"),
            ("attempts.npz", "paths_sha"),
            ("geometry.json", "geometry_sha"),
        ]:
            self.assertEqual(g.gen.digest(P / name), self.meta[field])
        self.assertEqual(self.meta["protocol_sha"], g.gen.digest(g.HERE / "protocol.sha256"))
        self.assertEqual(g.gen.fit(g.DOMAIN, self.c)[2]["source"], self.geo["source"])

    def test_every_node(self):
        with np.load(P / "attempts.npz") as z:
            self.assertEqual(z["paths"].shape, (24, 5, 639, 3))
            for r, q, x in zip(self.geo["all_rows"], z["angles"], z["paths"], strict=True):
                self.assertTrue(np.all(np.abs(q) <= self.c.bound + 1e-12))
                check = []
                for angle, node, m in zip(q, x, r["nodes"], strict=True):
                    np.testing.assert_allclose(self.c.map(angle), node, atol=1e-11, rtol=0.0)
                    check.append(self.c.check(node)["ok"])
                    self.assertEqual(check[-1], m["ok"])
                self.assertEqual(r["valid"], all(check) and self.c.check(x[-1])["max_nm"] < 0.77)

    def test_selection(self):
        def key(i):
            r = self.geo["all_rows"][i]
            return (
                not r["valid"],
                not r["geometric"],
                max(0.0, r["nodes"][-1]["max_nm"] - 0.77),
                r["loss"],
                i,
            )

        winners = [min(range(i, i + 6), key=key) for i in range(0, 24, 6)]
        self.assertEqual(winners, self.geo["chosen"])
        with np.load(P / "pool.npz") as p, np.load(P / "attempts.npz") as z:
            np.testing.assert_array_equal(p["starts"], z["paths"][winners, -1])
            np.testing.assert_array_equal(p["target"], -np.ones(4))
            np.testing.assert_array_equal(p["ids"], np.arange(4))
            self.assertEqual(np.flatnonzero(p["valid"]).tolist(), self.meta["selected"])

    def test_diagnostic(self):
        with tempfile.TemporaryDirectory(dir=g.HERE) as tmp:
            f = Path(tmp) / "cases.csv"
            inspect35.summarize(P, f)
            a = np.genfromtxt(f, delimiter=",", skip_header=1)
            b = np.genfromtxt(P.parent / "cases.csv", delimiter=",", skip_header=1)
            np.testing.assert_allclose(a, b, atol=1.0e-10, rtol=1.0e-10, equal_nan=True)


if __name__ == "__main__":
    unittest.main()
