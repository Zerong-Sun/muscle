"""Checks for the historical audit, without access to holdout outcomes."""

import csv
import io
import json
import unittest
from collections import Counter

from outcomes import build, classify, delta, index_measurements
from replay import HERE, choose, replay, rows


class PhaseThree(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.outputs = build()

    def test_rebuild(self):
        for name, data in {**replay()[2], **self.outputs}.items():
            self.assertEqual((HERE / name).read_text(), data, name)

    def test_closed_ledger(self):
        slots = rows("phase3/slots.csv")
        picks = rows("phase3/choices.csv")
        self.assertEqual(len(slots), 320)
        self.assertEqual(len({(r["task"], r["seed"], r["rep"]) for r in slots}), 320)
        self.assertEqual(len(picks), 40)
        self.assertTrue(all(r["joint"] == r["original"] for r in slots))
        self.assertTrue(
            all(r["actual_pick"] == "unrecorded" and r["confirmatory"] == "0" for r in picks)
        )
        self.assertTrue(
            all(r["origin"] == "original_pool_reused" for r in picks if r["arm"] == "joint")
        )
        self.assertFalse(any(k.endswith("_pct") for k in slots[0]))
        self.assertFalse(any(r["task"].startswith(("B04", "B05")) for r in slots))

    def test_effective_changes(self):
        slots = rows("phase3/slots.csv")
        self.assertEqual(sum(int(r["raw_delta_flag"]) for r in slots), 159)
        self.assertEqual(sum(int(r["direction_delta_flag"]) for r in slots), 29)
        self.assertTrue(all(r["raw_delta_flag"] == "0" for r in slots if r["order"] == "0"))
        self.assertTrue(
            all(r["direction_delta_flag"] == "0" for r in slots if r["task"].endswith("panel"))
        )
        self.assertTrue(all(r["static"] == r["dynamic"] for r in slots))
        self.assertLess(max(float(r["dynamic_static_max_abs"]) for r in slots), 1e-6)

    def test_missing_is_counted_once(self):
        cases = rows("phase3/cases.csv")
        by_scope = json.loads(self.outputs["summary.json"])["historical"]
        for scope, expected in [("open", (1, 2, 3)), ("panel", (2, 3, 0))]:
            part = [r for r in cases if r["task"].endswith(scope)]
            status = Counter(r["status"] for r in part if r["dynamic_original_changed"] == "1")
            self.assertEqual(tuple(status[k] for k in ("higher", "lower", "missing")), expected)
            self.assertEqual(status["missing"], by_scope[scope]["changed_missing"])
            self.assertTrue(all(r["mid_pp"] == "" for r in part if r["status"] == "missing"))

    def test_ties(self):
        self.assertEqual(choose(["a", "b", "b", "a"]), "a")
        self.assertEqual(choose(["b", "a"], {"a": 1, "b": 1}), "b")
        self.assertEqual(choose(["b", "a"], {"a": 2, "b": 1}), "a")
        ties = [r for r in rows("phase3/tie_audit.csv") if int(r["leaders"]) > 1]
        self.assertEqual(len(ties), 2)
        self.assertEqual({float(r["min_possible_mid_pp"]) for r in ties}, {-32})

    def test_matched_intervals(self):
        values = {"x": {"a": (1, 2, 3)}, "y": {"a": (3, 4, 5)}}
        self.assertEqual(delta("x", "x", values), (0, 0, 0))
        self.assertIsNone(delta("z", "z", values))
        self.assertEqual(classify(delta("x", "y", values)), "overlap")
        values["y"] = {"b": (3, 4, 5)}
        with self.assertRaises(ValueError):
            delta("x", "y", values)

    def test_bad_measurements(self):
        r = rows("alkali_sampling/measurements.csv")
        for altered in (r + [r[0]], r[1:], [dict(r[0], hours="0")] + r[1:]):
            with self.assertRaises(ValueError):
                index_measurements(altered, {"BPN": {}})

    def test_crossover(self):
        data = rows("phase3/cross_axis.csv")
        self.assertEqual(len({(r["axis"], r["level"]) for r in data}), 8)
        self.assertEqual(len({r["common_pick"] for r in data}), 1)
        self.assertEqual(sum(int(r["in_original_table"]) for r in data), 2)
        self.assertTrue(all(int(r["selection_gap_pp"]) == 0 for r in data))

    def test_task_reconciliation(self):
        comparisons = list(csv.DictReader(io.StringIO(self.outputs["contrasts.csv"])))
        self.assertEqual(len(comparisons), 40)
        self.assertTrue(all(r["changed_set"] == "0" for r in comparisons))
        diff = [r for r in comparisons if r["pick_changed"] == "1"]
        self.assertEqual(len(diff), 3)
        self.assertEqual({r["task"] for r in diff}, {"H05-open"})
        self.assertEqual({float(r["mid_pp"]) for r in diff}, {-32})
        self.assertTrue(all(int(r["eligible"]) == 0 for r in rows("phase3/eligibility.csv")))
        self.assertIsNone(json.loads(self.outputs["summary.json"])["formal_outcome"])
