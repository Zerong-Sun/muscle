"""Numerical and data integrity checks on the aggregate evidence only."""

import itertools
import math
import shutil
import tempfile
import unittest
from pathlib import Path
from statistics import mean

import rescore as rs


def example(events, delta=0):
    z = dict(margin=delta, n_total=len(events), n=sum(g > delta for g, _ in events))
    for result in rs.LABELS:
        gaps = [g for g, y in events if y == result and g > delta]
        z[result] = len(gaps)
        for name, fun in [
            ("gap", lambda x: x),
            ("cap5", lambda x: min(x, 5)),
            ("cap10", lambda x: min(x, 10)),
            ("pair_gap", lambda x: x),
            ("pair_equal", lambda x: 1),
        ]:
            z[name + "_" + result] = sum(map(fun, gaps))
    return z


class HistoricalChecks(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.outputs = rs.compute()

    def test_small_error(self):
        a = rs.metrics([example([(1, "wrong"), (21, "correct")])])
        b = rs.metrics([example([(21, "wrong"), (1, "correct")])])
        self.assertEqual(a["ordinary"], b["ordinary"])
        self.assertAlmostEqual(a["weighted"], 21 / 22)
        self.assertEqual((a["loss"], b["loss"]), (0.5, 10.5))

    def test_ties(self):
        z = rs.metrics([example([(2, "tied"), (8, "tied")])])
        self.assertEqual((z["weighted"], z["loss"], z["tie_rate"]), (0.5, 2.5, 1))
        self.assertIsNone(z["decided_loss"])

    def test_missing_denominator(self):
        x = rs.metrics([example([(5, "correct")], 5)])
        self.assertEqual(x["n"], 0)
        self.assertIsNone(x["weighted"])
        self.assertIsNone(x["loss"])

    def test_coverage(self):
        m = self.outputs["margins"]
        self.assertEqual(len(m), 60)
        for t, n in zip(rs.GAPS, [2837, 2778, 2532, 2472, 2218, 2181, 1974, 1774, 1588, 911]):
            r = [z for z in m if z["margin"] == t]
            self.assertEqual({z["n"] for z in r}, {n})
            self.assertEqual({z["sources"] for z in r}, {7 if t != 10 else 6})

    def test_equivalence(self):
        for z in self.outputs["sources"] + self.outputs["transfer"]:
            if z["n"]:
                self.assertAlmostEqual(z["ordinary"], (z["correct"] + 0.5 * z["tied"]) / z["n"])
                self.assertAlmostEqual(1 - z["weighted"], z["loss"] * z["n"] / z["gap_sum"])

    def test_bootstrap(self):
        d = [7, -2, 3, 0]
        v = sorted(mean(x) for x in itertools.product(d, repeat=4))
        a = rs.bootstrap(d)
        self.assertEqual(
            (a["lower"], a["upper"]), (v[math.ceil(0.025 * 256) - 1], v[math.ceil(0.975 * 256) - 1])
        )

    def test_bound(self):
        a = [
            r
            for r in self.outputs["reading_error"]
            if r["baseline"] == "equal" and r["aggregation"] == "source_mean"
        ]
        self.assertGreater(a[1]["lower"], 0)
        self.assertLess(a[2]["lower"], 0)
        for r in a:
            self.assertAlmostEqual(mean([r["upper"], r["lower"]]), r["loss_saved_pp"])

    def test_original(self):
        vals = {
            r["method"]: r
            for r in self.outputs["overview"]
            if r["aggregation"] == "source_mean" and r["scope"] == "all"
        }
        for k, old, now in [
            ("equal", 61.70, 71.66),
            ("simple_count", 63.30, 70.53),
            ("fixed", 66.13, 74.97),
        ]:
            self.assertEqual(
                (round(vals[k]["ordinary"] * 100, 2), round(vals[k]["weighted"] * 100, 2)),
                (old, now),
            )
        self.assertIsNone(vals["simple_count"]["decided_loss"])

    def test_subset(self):
        a, b, c = self.outputs["agreement"]
        self.assertEqual(a["n"] + b["n"], 2837)
        self.assertEqual((a["n"], a["wrong"], a["sources"]), (1364, 293, 6))
        self.assertAlmostEqual(a["coverage"] * a["loss"] + b["coverage"] * b["loss"], c["loss"])

    def test_repeated_pairs(self):
        for m in rs.METHODS:
            rows = [
                r
                for r in rs.read(rs.ROOT / "evidence/sums.csv")
                if r["method"] == m and r["scope"] == "external" and float(r["margin"]) == 0
            ]
            self.assertAlmostEqual(
                sum(float(z["pair_equal_" + k]) for z in rows for k in rs.LABELS), 2658
            )

    def damage(self, change):
        with tempfile.TemporaryDirectory() as path:
            d = Path(path)
            shutil.copytree(rs.ROOT / "evidence", d / "evidence")
            p = d / "evidence" / "sums.csv"
            a = rs.read(p)
            change(a)
            p.write_bytes(rs.packed(a))
            with self.assertRaises(ValueError):
                rs.compute(d)

    def test_bad_source(self):
        self.damage(lambda z: z.append(z[0]))

    def test_bad_denominator(self):
        self.damage(lambda z: z[1].update(n="99"))

    def test_wrong_assignment(self):
        self.damage(lambda z: z[0].update(tied="1", wrong="13"))


if __name__ == "__main__":
    unittest.main()
