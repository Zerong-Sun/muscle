"""Regression checks for the archived evidence, run with Python's unittest."""

import json
import runpy
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parent
audit = runpy.run_path(str(ROOT / "audit.py"))


class EvidenceTests(unittest.TestCase):
    def test_snapshot(self):
        results = audit["build"]()
        for name, content in results.items():
            self.assertEqual((ROOT / name).read_text(encoding="utf-8"), content, name)
        result = json.loads(results["summary.json"])
        old = result["historical"]
        self.assertEqual((old["rows"], old["pairs"], old["decidable_pairs"]), (106, 39, 37))
        self.assertEqual(old["states"], {"hit": 66, "miss": 15, "unresolved": 25})
        self.assertEqual(old["switches_with_recorded_same_buffer"], ["BSP165-03", "XynA-01"])
        self.assertEqual(len(old["switches"]), 3)
        self.assertEqual(
            (result["added_ph"], result["added_temperatures"], result["reused_rows"]), (78, 45, 10)
        )
        self.assertEqual(
            result["original_pair_status"], dict(both=2, neither=16, no_old_direction=2, ph_only=19)
        )
        self.assertEqual(result["replay"]["missing_readout"], 65)

    def test_graph_rounding_and_reuse(self):
        points = audit["transcribe"]()
        prior = [r for r in points if r["reported_pct"] != ""]
        self.assertEqual(len(prior), 5)
        self.assertEqual(sorted(r["used_pct"] for r in prior), [0, 0, 9, 43, 78])
        self.assertTrue(any(r["used_pct"] > 100 for r in points))
        self.assertEqual(sum(r["used_pct"] == 0 for r in prior), 2)

    def test_strict_separation_and_shared_arms(self):
        rows = audit["read"](ROOT / "pairs.csv")
        self.assertTrue(any(abs(int(r["gap_pp"])) == 6 for r in rows))
        for r in rows:
            self.assertEqual(
                int(r["separated_3pp"]), int(abs(int(r["a_pct"]) - int(r["b_pct"])) > 6)
            )
        g = audit["read"](ROOT / "coverage.csv")
        for margin in (2, 3, 5):
            both = {
                r["pair_id"]
                for r in g
                if r["scope"] == "baseline_extended"
                and all(int(r[f"{axis}_clear_{margin}"]) >= 2 for axis in ("pH", "temp_C"))
            }
            self.assertEqual(both, {"XynR-05", "XynR-06"})

    def test_mixed_exposure_rejected(self):
        sources = {r["source"]: r for r in audit["read"](ROOT / "sources.csv")}
        ledger, _, _ = audit["historic"](sources)
        for field in ("pH", "minutes"):
            points = audit["transcribe"]()
            row = next(
                r
                for r in points
                if r["source"] == "XynR" and r["arm"] == "A" and r["axis"] == "temp_C"
            )
            row[field] = "999"
            with self.assertRaisesRegex(ValueError, "XynR-06"):
                audit["paired"](points, ledger, sources)


if __name__ == "__main__":
    unittest.main()
