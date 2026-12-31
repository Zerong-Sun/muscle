"""Independent replay using only Python, NumPy and existing archives, no LP solver."""

import csv
import sys
import tempfile
import unittest
from fractions import Fraction
from pathlib import Path

import audit34 as audit
import certificate34 as c
import features34 as f
import numpy as np
import ties34 as ties
import trade34 as trade

R = f.HERE / "results"


class OfflineTests(unittest.TestCase):
    def test_receipts_and_replay(self):
        f.digests(f.HERE / "ties.sha256")
        with tempfile.TemporaryDirectory(dir=f.HERE) as temp:
            out = Path(temp) / "stats"
            audit.audit(R, out)
            for table in sorted((R / "analysis").glob("*.csv")):
                self.assertEqual(table.read_bytes(), (out / table.name).read_bytes())
            meta = f.read(out / "audit.json")
            self.assertEqual(meta["certificate_count"], 78)
            self.assertLessEqual(meta["largest_gap"], 1.0e-11)
            self.assertEqual(meta["program"], f.read(R / "analysis/audit.json")["program"])
        self.assertNotIn("scipy.optimize", sys.modules)

    def test_exact_fraction(self):
        # Every candidate has complementary contacts. Each marginal individually
        # could reach one, but their common l-infinity distance to (1,1) is 1/2.
        x = np.array([[1, 0], [0, 2]], dtype=np.int64)
        den = np.array([1, 2])
        target = np.array([10, 20])
        self.assertEqual(c.lower(x, den, target, 10, np.array([1, 1]))[0], Fraction(1, 2))
        self.assertEqual(c.upper(x, den, target, 10, np.array([5, 5]))[0], Fraction(1, 2))
        self.assertEqual(c.lower(x, den, target, 10, np.zeros(2, int))[0], Fraction(0))
        with self.assertRaises(ValueError):
            c.verify(x, den, target, 10, {"w": [[0, 1]], "u": [[0, 1], [1, 1]]})
        with self.assertRaises(ValueError):
            c.upper(x, den, target, 10, np.array([3, -1]))
        with self.assertRaises(ValueError):
            c.vector([[1, 1], [1, 1]], 2)

    def test_pair_counts_and_segments(self):
        for d, n in zip(f.DOMAINS, [904, 955, 911], strict=True):
            h = f.Features(d)
            self.assertEqual(len(h.pairs), n)
            self.assertFalse(set(h.local.ravel()) & set(h.pairs.ravel()))
            self.assertTrue(np.all(np.diff(h.pairs, axis=1) >= 4))
            seen = np.sort(np.concatenate(list(h.groups.values())))
            np.testing.assert_array_equal(seen, np.flatnonzero(h.native))
            self.assertTrue(
                np.all(
                    h.counts(h.a[None])[0, 3 : h.cut["regions"]] == h.divisor[3 : h.cut["regions"]]
                )
            )
            expected = np.arange(1, len(h.ca) + 1) - 1
            self.assertEqual(max(np.bincount(h.blocks)[1:]) - min(np.bincount(h.blocks)[1:]), 1)
            np.testing.assert_array_equal(h.blocks[expected], np.sort(h.blocks))

    def test_reference_and_pool_order(self):
        for d in f.DOMAINS:
            h = f.Features(d)
            with np.load(f.ref.INTERNAL / "data" / (d + ".npz")) as z:
                x = z["refs"]
                for k, counts in enumerate(h.references(0, 5)):
                    xyz = x[k].astype(float)
                    a, b = h.local.T
                    dist = np.sqrt(((xyz[:, a] - xyz[:, b]) ** 2).sum(-1))
                    opened = (dist >= 0.83).all(1).sum()
                    closed = (dist < 0.77).all(1).sum()
                    self.assertEqual(counts[:3].tolist(), [closed, 400 - opened - closed, opened])
                    i, j = h.pairs.T
                    np.testing.assert_array_equal(
                        counts[h.cut["regions"] :],
                        (np.linalg.norm(xyz[:, i] - xyz[:, j], axis=-1) < 0.8).sum(0),
                    )
            pools = h.pools()
            expected = [80, 80, 160, 192] + ([232] if d == "1ha8A00" else [])
            self.assertEqual([len(x) for x, _ in pools.values()], expected)
            np.testing.assert_array_equal(pools["combined"][0], pools["expanded"][0][:160])
            for arm in ("direct", "deep"):
                with np.load(f.ROOT / "v31/results" / d / (arm + ".npz")) as z:
                    for i in (0, 15):
                        np.testing.assert_array_equal(
                            h.counts(z["paths"][i, 1:]), pools[arm][0][5 * i : 5 * i + 5]
                        )

    def test_independent_constraints(self):
        h = f.Features("1e8rA00")
        counts = h.pools()[f.PRIMARY][0]
        k = h.names.index("B1-4")
        self.assertEqual(h.divisor[k], 16)
        self.assertEqual(min(counts[:, 2] + counts[:, k]), 12)
        held = h.references(2, 5).sum(0)
        self.assertEqual(
            Fraction(12 * 1200 - int(held[2] + held[k]), 1200 * 17), Fraction(1293, 6800)
        )
        h = f.Features("1ha8A00")
        self.assertEqual(h.metadata()["group_members"]["B2-3"], [[24, 28]])
        self.assertTrue((h.pools()["plus35"][0][:, h.names.index("B2-3")] == 1).all())
        h = f.Features("1kwgA03")
        x = h.pools()[f.PRIMARY][0]
        v = x[:, 2] - sum(x[:, h.names.index(k)] for k in ("B2-2", "B3-3", "B4-4"))
        self.assertEqual(max(x[:, 1] + v), -7)
        self.assertEqual(max(x[:, h.names.index("C1-18")]), 0)

    def test_ties_and_lagrangian(self):
        for d in f.DOMAINS:
            data = ties.matrix(d, R)
            probes = f.read(R / "ties.json")["results"][d]
            result = ties.check(data, probes["witnesses"])
            self.assertEqual(result, probes["errors"])
            obj = f.read(R / "trade.json")["results"][d]
            proof = trade.exact(data, obj["evidence"])
            self.assertEqual(proof, obj["proof"])
            self.assertLessEqual(Fraction(proof["lower"]), Fraction(result["close"]["transfer"]))
            self.assertGreater(Fraction(proof["lower"]), Fraction(1, 20))
            self.assertLess(result["close"]["error"] - proof["value"], 1.0e-8)

    def test_monotonic_optima(self):
        with (R / "analysis/summary.csv").open() as stream:
            rows = list(csv.DictReader(stream))
        opt = {(r["domain"], r["pool"], r["layer"]): float(r["oracle"]) for r in rows}
        for d in f.DOMAINS:
            for layer in f.LAYERS:
                base = opt[d, "combined", layer]
                for arm in ("direct", "deep"):
                    self.assertLessEqual(base, opt[d, arm, layer] + 1e-9)
                self.assertLessEqual(opt[d, "expanded", layer], base + 1e-9)
            for pool in ("direct", "deep", "combined", "expanded"):
                self.assertTrue(np.all(np.diff([opt[d, pool, k] for k in f.LAYERS]) >= -1.0e-9))


if __name__ == "__main__":
    unittest.main()
