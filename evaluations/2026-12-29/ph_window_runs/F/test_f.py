"""Independent acceptance checks of the material ledger and contrast semantics."""

import csv
from collections import Counter
from pathlib import Path
from unittest import TestCase

HERE = Path(__file__).resolve().parent


def rows(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


class MaterialChecks(TestCase):
    def setUp(self):
        if not (HERE / "mixtures.csv").exists():
            self.skipTest("F requires the local evidence tables")
        obs = rows(HERE / "mixtures.csv")
        self.m = {r["record_id"]: r for r in obs}
        self.assertEqual(len(obs), len(self.m))
        self.pairs = rows(HERE / "comparisons.csv")

    def test_coordinates(self):
        cells = rows(HERE.parents[1] / "ph_window/primary/cells.csv")
        keys = {
            f"PMC{r['pmcid']}:T{r['table']}.r{r['tr_1based']}.c{r['cell_1based']}": r
            for r in cells
            if r["pool"] == "food_mix"
        }
        self.assertEqual(len(keys), 78)
        self.assertSetEqual(set(keys), {k for k, r in self.m.items() if r["batch"] == "F00"})
        for k, v in keys.items():
            self.assertEqual(v["type"], self.m[k]["direction"])
            self.assertTrue(self.m[k]["error"])
            self.assertIn(self.m[k]["value"], self.m[k]["raw"])
        self.assertEqual(self.m["PMC13512436:T1.r4.c2"]["value"], "7.59")
        self.assertEqual(self.m["PMC13512436:T1.r9.c3"]["value"], "26.39")

    def test_comparisons(self):
        for p in self.pairs:
            t, q = self.m[p["treatment_id"]], self.m[p["reference_id"]]
            for key in ("material_id", "study", "unit", "method", "denominator", "endpoint"):
                self.assertEqual(t[key], q[key])
            if p["kind"] == "ph_matched":
                for key in ("co_treatment", "stage", "hours", "process_order"):
                    self.assertEqual(t[key], q[key])
                self.assertNotEqual(t["exposure_ph"], q["exposure_ph"])
            if p["kind"] in {"joint", "unclear"}:
                self.assertEqual(p["delta"], "")
        a = {r["kind"]: r for r in self.pairs if r["treatment_id"] == "PMC9272034:T1.r7.c2"}
        self.assertEqual(a["ph_matched"]["delta"], "3.51")
        self.assertEqual(a["joint"]["reference_id"], "PMC9272034:T1.r2.c3")
        self.assertEqual(a["joint"]["delta"], "")

    def test_measures(self):
        ext = [r for r in self.m.values() if r["batch"] == "F01"]
        self.assertEqual(len(ext), 96)
        self.assertEqual(
            Counter(r["reporting"] for r in ext),
            {"digitized_interval": 73, "table": 10, "text": 13},
        )
        for r in ext:
            if r["reporting"] == "digitized_interval":
                self.assertLess(float(r["lower"]), float(r["value"]))
                self.assertGreater(float(r["upper"]), float(r["value"]))
                self.assertEqual(r["error"], "")
        self.assertTrue(all(r["single_chain_eligible"] == "0" for r in self.m.values()))
        self.assertEqual(self.m["PMC6392840:Fig3.pH12.v4"]["value"], "41.6")
        self.assertEqual(self.m["PMC6392840:Fig3.pH12.v4"]["reporting"], "text")
        self.assertEqual(self.m["PMC8227346:Fig2A.C12"]["return_ph"], "7")
        self.assertEqual(self.m["PMC11396366:T1.r3.c2"]["return_ph"], "")
        self.assertEqual(self.m["PMC11396366:T1.r2.c2"]["return_ph"], "7")

    def test_no_duplicate_or_unscreened(self):
        work = rows(HERE.parents[3] / "prd/alkali/ph_window_tasks/inputs/F_sources.csv")
        log = rows(HERE / "screening_log.csv")
        self.assertEqual(
            Counter(r["batch"] for r in log), {"F00": 7, "F01": 5, "F02": 72, "local": 2}
        )
        self.assertEqual(len({r["study"] for r in log}), 86)
        self.assertEqual(
            {(r["pmcid"], r["doi"]) for r in work},
            {(r["pmcid"], r["study"]) for r in log if r["batch"] != "local"},
        )
        self.assertEqual(sum(int(r["rows"]) for r in log if r["batch"] in {"F02", "local"}), 0)
        self.assertTrue(all(r["reason"] and r["source"] and r["verdict"] for r in log))
