"""Tests for phase-one evidence coverage, split integrity and exclusion handling."""

import csv
import io
import json
import runpy
import unittest
from pathlib import Path

HERE = Path(__file__).resolve().parent
audit = runpy.run_path(str(HERE / "audit.py"))
read = audit["read"]


class PhaseOneTests(unittest.TestCase):
    def test_snapshot(self):
        result = audit["build"]()
        for name, value in result.items():
            self.assertEqual((HERE / name).read_text(), value, name)
        stats = json.loads(result["summary.json"])
        self.assertEqual(stats["comparisons"], {"T": 98, "pH": 52})
        self.assertEqual(
            [stats[k] for k in ("T_all_0", "T_all_3", "T_fixed_3", "T_pH_fixed_3")], [15, 12, 3, 1]
        )
        self.assertEqual(len(list(csv.DictReader(io.StringIO(result["coverage.csv"])))), 16)
        self.assertEqual(stats["reserved_groups"]["candidate"], 2)
        self.assertEqual(stats["brenda_unique_common"], 469)
        self.assertEqual(stats["unique_pmcs"], 2339)

    def test_mixed_conditions(self):
        src = {r["study"]: r for r in read("development.csv")}
        for field in ("minutes", "fixed_condition", "arm"):
            traces = read("traces.csv")
            traces[0][field] = "B" if field == "arm" else "91"
            with self.assertRaises(ValueError):
                audit["pairs"](traces, src)

    def test_distinct_times_are_not_common_temperatures(self):
        row = read("paired.csv")[0]
        row["a_pct"] = 80
        row["b_pct"] = 40
        second = dict(row, minutes="999", level="85")
        self.assertEqual(audit["summarize"]([row, second])[0]["T_max_3"], 1)
        second.update(minutes=row["minutes"], a_pct=46)
        self.assertEqual(audit["summarize"]([row, second])[0]["T_max_3"], 1)

    def test_reserve_has_no_labels(self):
        registry = read("holdout/register.csv")
        self.assertEqual(len(registry), 8)
        self.assertEqual(
            {r["group"] for r in registry if r["status"] == "candidate"}, {"B04", "B05"}
        )
        self.assertFalse(
            {"a_pct", "b_pct", "gap", "effect", "outcome", "value"} & registry[0].keys()
        )
        self.assertFalse({r["pmcid"] for r in registry} & {r["pmcid"] for r in read("figures.csv")})
        # A held-out paper must be rejected if it is added to the development list.
        with self.assertRaises(ValueError):
            audit["verify_reserve"]({"leaked": registry[-1]})

    def test_reader_comparison(self):
        values, summary = runpy.run_path(str(HERE / "reread.py"))["run"]()
        self.assertEqual(audit["csvstr"](values), (HERE / "reader_comparison.csv").read_text())
        self.assertEqual(summary, json.loads((HERE / "reader_summary.json").read_text()))
        self.assertEqual(summary["points"], 78)
        self.assertEqual(summary["outcome"], {"same": 27, "boundary": 1, "unresolved": 11})
        self.assertEqual([v["pair"] for v in values if v["outcome"] == "boundary"], ["BSP165-03"])

    def test_endpoints_preserve_series_and_uncertainty(self):
        rows = read("paired.csv")
        thermal = [r for r in audit["endpoints"](rows) if r["axis"] == "T"]
        self.assertEqual(len(thermal), 5)
        self.assertEqual({r["pair"] for r in thermal if r["exceeds_12pp"]}, {"TaBglI-AB"})
        first = dict(rows[0], a_pct=30, b_pct=30)
        last = dict(first, level=40, a_pct=42)
        self.assertFalse(audit["endpoints"]([last, first])[0]["exceeds_12pp"])
        self.assertFalse(audit["endpoints"]([first, dict(last, minutes="7")]))

    def test_readers_work_without_answers(self):
        rows = read("reread_blank.csv")
        self.assertEqual(len(rows), 39)
        self.assertTrue(all(not r["reference_pct"] and not r["other_pct"] for r in rows))


if __name__ == "__main__":
    unittest.main()
