"""Synthetic anonymous fixtures only. No designs or blind outcomes."""

import unittest

from assessment import P, assess, contrast, requirements, score_diagnostics
from audit import audit


def fixture(extra=False):
    tasks = []
    results = {}
    for i in range(34 + int(extra)):
        block = i % 34
        levels = {"T": ["t1", "t2"], "pH": ["p1", "p2", "p3"]}
        arms = {}
        for arm, value in zip(P["arms"], (40, 41, 50, 60), strict=True):
            code = f"item-{i}-{arm}"
            arms[arm] = dict(cost=1, outputs=[code] * 32, pick=code)
            for axis, levels_ in levels.items():
                for level in levels_:
                    results[(i + 1, code, axis, level)] = value + (
                        2 if axis == "T" and arm == "dynamic" else 0
                    )
        tasks.append(dict(task=i + 1, block="group-" + str(block), levels=levels, arms=arms))
    return tasks, results


class TestPhaseTwo(unittest.TestCase):
    def test_pins(self):
        self.assertFalse(audit()["release"])

    def test_exact_hurdles(self):
        self.assertFalse(contrast([3] * 34, 3, 34)["clears"])
        self.assertFalse(contrast([0] * 33 + [120], 3, 34)["clears"])
        self.assertEqual(requirements(4, 20, 4, 1), (5, 34))
        self.assertGreater(requirements(6, 1, 2, 9)[1], 34)
        with self.assertRaises(ValueError):
            requirements(None, 0, 1, 1)

    def test_equal_weight_and_hierarchy(self):
        tasks, results = fixture(extra=True)
        for key in results:
            if key[0] == 35 and key[1].endswith("dynamic"):
                results[key] += 4
        report = assess(tasks, results, 3, 34)
        c = report["contrasts"]
        self.assertAlmostEqual(c["dynamic-original"]["mean_pp"], 11 + 2 / 34)
        self.assertTrue(c["dynamic-static"]["passes_hierarchy"])
        self.assertFalse(c["joint-original"]["passes_hierarchy"])
        self.assertEqual(report["counts"]["dynamic_duplicate_slots"], 31 * 35)

    def test_axis_and_response(self):
        report = assess(*fixture(), 3, 34)
        stat = report["contrasts"]["dynamic-original"]
        self.assertEqual(stat["by_axis_pp"], {"T": 12, "pH": 10})
        self.assertEqual(report["response"]["dynamic-original"]["pick_change_rate"], 1)
        self.assertEqual(report["duplicate_rates"]["dynamic"], 31 / 32)

    def test_same_selection(self):
        tasks, results = fixture()
        for r in tasks:
            a = r["arms"]
            a["dynamic"]["outputs"][0] = a["original"]["pick"]
            a["dynamic"]["pick"] = a["original"]["pick"]
        results = {k: v for k, v in results.items() if not k[1].endswith("dynamic")}
        report = assess(tasks, results, 3, 34)
        self.assertEqual(report["contrasts"]["dynamic-original"]["mean_pp"], 0)
        self.assertTrue(report["tasks"][0]["changed_set"])
        self.assertFalse(report["tasks"][0]["changed_pick"])
        self.assertFalse(report["contrasts"]["dynamic-original"]["passes_hierarchy"])

    def test_secondary_cannot_rescue_primary(self):
        tasks, results = fixture()
        for k in results:
            if k[1].endswith("original"):
                results[k] = 55
        r = assess(tasks, results, 3, 34)
        self.assertFalse(r["contrasts"]["dynamic-static"]["passes_hierarchy"])
        self.assertTrue(r["tasks"][0]["loss"])

    def test_incomplete(self):
        tasks, results = fixture()
        results.popitem()
        report = assess(tasks, results, 3, 34)
        self.assertLess(report["coverage"], 1)
        self.assertFalse(report["contrasts"])

    def test_malformed(self):
        for change in (
            "same_id",
            "budget",
            "missing_group",
            "missing_axis",
            "extra",
            "nan",
            "sealed",
            "duplicate_level",
            "unoffered",
        ):
            tasks, results = fixture()
            first = tasks[0]
            if change == "same_id":
                first["arms"]["dynamic"]["outputs"][1] = tasks[1]["arms"]["dynamic"]["pick"]
            elif change == "budget":
                first["arms"]["static"]["cost"] = 1.01
            elif change == "missing_group":
                tasks.pop()
            elif change == "missing_axis":
                first["levels"].pop("T")
            elif change == "extra":
                results[(1234, "unlocked", "T", "test")] = 0
            elif change == "nan":
                results[next(iter(results))] = float("nan")
            elif change == "sealed":
                first["block"] = "B04"
            elif change == "duplicate_level":
                first["levels"]["T"] = ["t1", "t1"]
            elif change == "unoffered":
                first["arms"]["joint"]["pick"] = "not offered"
            with self.subTest(change=change), self.assertRaises(ValueError):
                assess(tasks, results, 3, 34)

    def test_score(self):
        r = score_diagnostics([10, -15], [10, None], [1, 1])
        self.assertEqual(r["answered"], 0.5)
        self.assertTrue(r["missed_reversal"])
        r = score_diagnostics([10, -15], [10, -15], [1, 1])
        self.assertEqual(r["delta_mae_improvement_pp"], 25)
        self.assertEqual(r["loss_saved_pp"], 7.5)
