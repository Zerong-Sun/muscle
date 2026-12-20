"""Check portability, statistical edge cases, and parity with the frozen benchmark."""

import csv
import importlib.util
import itertools
import math
import sqlite3
import tempfile
import unittest
from collections import Counter
from contextlib import closing
from pathlib import Path

from score import FIELDS, METRICS, evaluate, metrics, paired_interval, read, summarize

ROOT = Path(__file__).resolve().parent
DEMO = list(read(ROOT / "example/demo.csv"))


def table(name):
    with (ROOT / "benchmark" / name).open(encoding="utf-8-sig") as f:
        return list(csv.DictReader(f))


class Tests(unittest.TestCase):
    def test_small_gap(self):
        overview, by_source, intervals = evaluate(DEMO, baseline="reference")
        a = by_source[2]
        self.assertEqual((a["method"], a["correct"], a["tied"], a["wrong"]), ("review", 2, 0, 1))
        self.assertAlmostEqual(a["weighted"], 59 / 60)
        self.assertAlmostEqual(a["ordinary"], 2 / 3)
        self.assertAlmostEqual(a["loss"], 1 / 3)
        self.assertAlmostEqual(overview[2]["weighted"], (59 / 60 + 0.5) / 2)
        self.assertAlmostEqual(overview[3]["weighted"], 64 / 70)
        self.assertEqual(intervals[0]["draws"], 4)
        self.assertIsNone(overview[2]["decided_loss"])

    def test_strict_boundary(self):
        summary, sources, _ = evaluate(DEMO, margin=1)
        self.assertEqual(sources[2]["n"], 2)
        self.assertEqual(sources[2]["weighted"], 1)
        self.assertAlmostEqual(summary[2]["gap_coverage"], 69 / 70)
        self.assertAlmostEqual(summary[2]["pair_coverage"], 0.75)
        self.assertEqual(evaluate(DEMO, margin=10)[0][0]["sources"], 1)

    def test_tolerance(self):
        self.assertEqual(evaluate(DEMO, tolerance=1)[1][2]["tied"], 2)
        self.assertEqual(evaluate(DEMO, tolerance=2)[1][2]["tied"], 3)

    def test_no_denominator(self):
        rows, _, ints = evaluate(DEMO, margin=30, baseline="review")
        self.assertIsNone(rows[0]["weighted"])
        self.assertIsNone(ints[0]["lower"])
        self.assertEqual(rows[0]["sources"], 0)
        self.assertEqual(rows[0]["pair_coverage"], 0)

    def test_truth_ties(self):
        rows, _, _ = evaluate([dict(r, observed=5) for r in DEMO])
        self.assertEqual(rows[0]["measured_ties"], 4)
        self.assertIsNone(rows[0]["pair_coverage"])

    def test_reverse(self):
        self.assertAlmostEqual(evaluate(DEMO, lower=["review"])[1][2]["weighted"], 1 / 60)
        self.assertRaises(ValueError, evaluate, DEMO, lower=["missing"])

    def test_noncomparable(self):
        x = DEMO + [dict(r, unit="ln") for r in DEMO] + [dict(r, endpoint="other") for r in DEMO]
        self.assertEqual([q["n"] for q in evaluate(x)[0]], [4] * 12)
        self.assertRaises(ValueError, evaluate, x, margin=1)
        self.assertEqual(evaluate(DEMO + [dict(r, panel="p3") for r in DEMO])[0][0]["n"], 8)

    def test_refuse(self):
        for rows in [[], DEMO[:-1], DEMO + [DEMO[0]], [dict(DEMO[0], observed=77)] + DEMO[1:]]:
            self.assertRaises(ValueError, evaluate, rows)
        for val in ("", None, "NaN", "inf", "-inf", "abc"):
            self.assertRaises(ValueError, evaluate, [dict(DEMO[0], predicted=val)] + DEMO[1:])
        self.assertRaises(ValueError, evaluate, DEMO, margin=-1)

    def test_interval(self):
        values = [1, 2, 6]
        all_draws = sorted(math.fsum(x) / 3 for x in itertools.product(values, repeat=3))
        res = paired_interval(values)
        self.assertEqual(
            (res["lower"], res["upper"], res["draws"]), (all_draws[0], all_draws[-1], 27)
        )
        self.assertIsNone(paired_interval([1])["lower"])
        self.assertEqual(paired_interval(list(range(8))), paired_interval(list(range(8))))

    def db_check(self, driver, suffix):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / ("test" + suffix)
            with closing(driver.connect(str(path))) as db:
                db.execute("CREATE TABLE scores (" + ", ".join(f'"{k}" TEXT' for k in FIELDS) + ")")
                db.executemany(
                    "INSERT INTO scores VALUES(?,?,?,?,?,?,?,?)",
                    [[r[k] for k in FIELDS] for r in DEMO],
                )
                db.commit()
            before = path.read_bytes()
            self.assertEqual(evaluate(read(path, "scores")), evaluate(DEMO))
            self.assertEqual(before, path.read_bytes())
            self.assertRaises(ValueError, list, read(path, "scores;SELECT 1"))

    def test_sqlite(self):
        self.db_check(sqlite3, ".sqlite")

    @unittest.skipUnless(importlib.util.find_spec("duckdb"), "DuckDB optional")
    def test_duckdb(self):
        import duckdb

        self.db_check(duckdb, ".duckdb")

    def test_replay(self):
        def stats(row):
            return Counter(
                {
                    k: float(row[k])
                    for k in ("correct", "tied", "wrong", "gap_correct", "gap_tied", "gap_wrong")
                }
            )

        raw = {
            (r["scope"], r["source"], r["method"], float(r["margin"])): stats(r)
            for r in table("evidence/sums.csv")
        }
        self.assertEqual(len(raw), 270)
        for r in table("data/sources.csv") + table("data/transfer.csv"):
            v = metrics(raw[r["scope"], r["source"], r["method"], float(r["margin"])])
            for k in METRICS:
                if r[k]:
                    self.assertAlmostEqual(v[k], float(r[k]), places=8)
                else:
                    self.assertIsNone(v[k])
        for r in table("data/overview.csv"):
            if r["scope"] == "all" and r["aggregation"] in ("source_mean", "all_pairs"):
                v = summarize(
                    [
                        g
                        for (s, _, m, t), g in raw.items()
                        if s == "external" and m == r["method"] and t == 0
                    ]
                )[r["aggregation"]]
                for k in METRICS:
                    if r[k]:
                        self.assertAlmostEqual(v[k], float(r[k]), places=8)
                    else:
                        self.assertIsNone(v[k])
        for r in table("data/intervals.csv"):
            k = r["metric"]
            if k not in ("ordinary", "weighted", "loss"):
                continue
            diffs = [
                (metrics(g)[k] - metrics(raw[s, src, r["baseline"], t])[k])
                * (-1 if k == "loss" else 100)
                for (s, src, m, t), g in raw.items()
                if s == "external" and m == "fixed" and t == 0
            ]
            got = paired_interval(diffs)
            for label in ("estimate", "lower", "upper", "draws"):
                self.assertAlmostEqual(got[label], float(r[label]), places=8)

    def test_external_aggregates(self):
        with (ROOT / "tables/xylanase_sources.csv").open() as f:
            src = list(csv.DictReader(f))
        with (ROOT / "tables/xylanase_summary.csv").open() as f:
            agg = list(csv.DictReader(f))
        self.assertEqual((len(src), len(agg)), (21, 14))
        for r in agg:
            groups = [
                Counter(
                    {
                        k: float(s[k])
                        for k in (
                            "correct",
                            "tied",
                            "wrong",
                            "gap_correct",
                            "gap_tied",
                            "gap_wrong",
                        )
                    }
                )
                for s in src
                if s["method"] == r["method"]
            ]
            self.assertEqual((len(groups), int(r["n"]), int(r["measured_ties"])), (3, 44, 1))
            for k, v in summarize(groups)[r["aggregation"]].items():
                if v is None:
                    self.assertEqual(r[k], "")
                else:
                    self.assertAlmostEqual(v, float(r[k]))


if __name__ == "__main__":
    unittest.main()
