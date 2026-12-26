"""Independent checks for one closed execution, using synthetic IDs for negative tests."""

import csv
import io
import json
import unittest
from collections import Counter

from audit_run import build, difference, verify_record
from worker import score

from archive import ROOT, P


class ExecutionTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.files = build()
        cls.tasks = json.loads((ROOT / "anonymous.json").read_text())
        cls.events = [json.loads(s) for s in (ROOT / "receipts.jsonl").read_text().splitlines()]

    def records(self, name):
        return list(csv.DictReader(io.StringIO(self.files[name])))

    def test_complete(self):
        for file, data in self.files.items():
            self.assertEqual(data, (ROOT / file).read_text())
        self.assertEqual(len(self.events), 80)
        self.assertEqual(len(self.tasks), 20)
        self.assertEqual(
            {
                set(r.keys()) == {"source", "pools", "ordinal"}
                if r["source"] == "observed"
                else set(r.keys()) == {"source", "ids", "masses", "ordinal", "uniforms"}
                for r in self.tasks.values()
            },
            {True},
        )
        self.assertFalse(P["allow_release"])

    def test_joint_fresh_recomputation(self):
        for event in self.events:
            r = json.loads(event["receipt"])
            self.assertEqual(
                score(dict(task=r["task"], arm=r["arm"], input=self.tasks[r["task"]])), r
            )

    def test_equal_units(self):
        ledger = self.records("accounting.csv")
        for arm in P["arms"]:
            self.assertEqual(sum(r["arm"] == arm for r in ledger), 20)
            self.assertEqual(sum(int(r["required"]) for r in ledger if r["arm"] == arm), 60)
        for r in ledger:
            self.assertEqual((r["slots"], r["seats"], r["retries"]), ("32", "1", "0"))
            self.assertLessEqual(int(r["cpu_ns"]), P["cpu_ns_cap"])
        checks = self.records("budget_check.csv")
        self.assertEqual(sum(int(r["all_within_original"]) for r in checks), 2)
        self.assertFalse(any(int(r["full_cost_verified"]) for r in checks))

    def test_reject_drift(self):
        event = self.events[0]
        r = json.loads(event["receipt"])
        for wrong in [
            dict(cpu_ns=P["cpu_ns_cap"] + 1),
            dict(input_sha256="modified"),
            dict(receipt=json.dumps(dict(r, pick="unseen"))),
            dict(receipt=json.dumps(dict(r, pool=r["pool"][:-1]))),
        ]:
            with self.assertRaises(ValueError):
                verify_record({**event, **wrong}, r["task"], r["arm"], self.tasks[r["task"]])

    def test_shared_pools(self):
        contrast = self.records("effects.csv")
        self.assertEqual(len(contrast), 80)
        self.assertTrue(
            all(not int(r["changed_slots"]) for r in contrast if r["contrast"] == "joint-original")
        )
        primary = [r for r in contrast if r["contrast"] == "dynamic-static"]
        self.assertTrue(all(r["changed_pick"] == r["changed_slots"] == "0" for r in primary))
        self.assertEqual(sum(r["status"] == "missing" for r in primary), 2)

    def test_joint_reasons(self):
        diagnoses = self.records("diagnosis.csv")
        self.assertEqual(
            Counter(r["joint_reason"] for r in diagnoses),
            {"single_id": 8, "agreement": 9, "tie_retained": 2, "different_pick": 1},
        )
        for r in diagnoses:
            if int(r["lead_exceeds_twice_changes"]):
                self.assertEqual(int(r["dynamic_pick_changed"]), 0)
            if r["max_static_dynamic_mass_gap"]:
                self.assertEqual(float(r["max_static_dynamic_mass_gap"]), 0)

    def test_reason_partition(self):
        r = json.loads(self.files["summary.json"])
        self.assertEqual(
            r["score_path"],
            dict(one_step=128, unchanged_context=33, direction_unchanged=130, direction_changed=29),
        )
        self.assertEqual(r["changed_option_selected"], 0)
        self.assertEqual(r["leading_option_changes"], 0)
        self.assertLess(r["max_affected_mass"], 0.0000022)
        self.assertFalse(r["full_budget_confirmed"])

    def test_opaque_ties_and_missing(self):
        packet = dict(
            task="test",
            arm="joint",
            input={
                "source": "observed",
                "pools": {arm: ["x"] * 17 + ["y"] * 15 for arm in P["arms"][:3]},
                "ordinal": {"x": 0, "y": 1},
            },
        )
        result = score(packet)
        self.assertTrue(result["conflict"] and result["rank_tie"])
        self.assertEqual(result["pick"], "x")
        self.assertEqual(difference("x", "x", {}), ("missing", "", "", ""))
        self.assertEqual(difference("x", "x", {"x": {"id": (2, 3, 4)}}), ("shared", 0, 0, 0))

    def test_shared_random_numbers(self):
        for task, t in self.tasks.items():
            if task.endswith("-frozen"):
                h = self.tasks[task.replace("-frozen", "-heldout")]
                self.assertEqual(h["uniforms"], t["uniforms"])
                self.assertEqual(t["ids"], h["ids"])
                self.assertEqual(t["masses"]["original"], h["masses"]["original"])


class BoundaryTests(unittest.TestCase):
    def setUp(self):
        self.packet = dict(
            task="fixture",
            arm="joint",
            input=dict(
                source="distribution",
                ids=["A", "B", "C"],
                ordinal={"A": 0, "B": 1, "C": 1},
                masses={key: [0.0, 1.0, 0.0] for key in P["arms"][:3]},
                uniforms=[0.0, 1.0 - 2**-53] * 16,
            ),
        )

    def test_zero_bins_and_roundoff(self):
        for total in [1, 1 - 1e-10]:
            self.packet["input"]["masses"]["original"] = [0, total, 0]
            self.assertEqual(score(self.packet)["pool"], ["B"] * 32)

        self.packet["input"]["masses"]["original"] = [0.5, 0.5 + 1e-10, 0]
        self.assertEqual(score(self.packet)["pool"], ["A", "B"] * 16)

    def test_reject_outcomes_malformed_numbers_and_bad_arms(self):
        import copy

        for field, bad in [
            ("outcome", 34),
            ("ids", ["A", "A", "C"]),
            ("ids", ["A", " ", "C"]),
            ("uniforms", [False] * 32),
            ("uniforms", [float("nan")] * 32),
            ("uniforms", [1] * 32),
            ("uniforms", [0] * 31),
            ("ordinal", {"A": True, "B": 0, "C": 0}),
            ("ordinal", {"A": 0}),
        ]:
            pkt = copy.deepcopy(self.packet)
            pkt["input"][field] = bad
            with self.subTest(field=field), self.assertRaises(ValueError):
                score(pkt)
        for invalid in (True, -1, 1.001, float("inf")):
            self.packet["input"]["masses"]["static"] = [0, invalid, 0]
            with self.assertRaises(ValueError):
                score(self.packet)
        for arm in ("unknown", "original"):
            pool = {"original": "x" * 32, "static": ["a"] * 32, "dynamic": ["a"] * 32}
            with self.assertRaises(ValueError):
                score(
                    dict(
                        task="test",
                        arm=arm,
                        input=dict(source="observed", pools=pool, ordinal={"x": 0}),
                    )
                )

    def test_duplicate_json_key(self):
        from worker import read_packet

        with self.assertRaises(ValueError):
            read_packet('{"arm":"static","arm":"original"}')

    def test_reject_invalid_clocks_extra_results_and_false_budget(self):
        tasks = json.loads((ROOT / "anonymous.json").read_text())
        line = json.loads((ROOT / "receipts.jsonl").read_text().splitlines()[0])
        record = json.loads(line["receipt"])
        for bad in [
            dict(cpu_ns=True),
            dict(wall_ns=0),
            dict(end_to_end_wall_ns=0),
            dict(overrun=0),
            dict(overrun=True),
            dict(receipt=json.dumps(dict(record, extra=0))),
        ]:
            with self.assertRaises(ValueError):
                verify_record({**line, **bad}, record["task"], record["arm"], tasks[record["task"]])

    def test_overrun_excludes_whole_task_and_tampering_fails(self):
        import tempfile
        from pathlib import Path
        from unittest.mock import patch

        from audit_run import check_repeat
        from execute import launch

        index = 0

        def synthetic(data):
            nonlocal index
            index += 1
            cpu = P["cpu_ns_cap"] + 1 if index == 3 else 42
            return dict(
                cpu_ns=cpu,
                wall_ns=cpu,
                end_to_end_wall_ns=cpu + 50,
                receipt=json.dumps(score(json.loads(data))),
            )

        with tempfile.TemporaryDirectory() as folder, patch("execute.isolated", synthetic):
            dst = Path(folder) / "repeat"
            record = launch(dst)
            self.assertEqual(record["within_budget"], 19)
            self.assertEqual(record["excluded_tasks"], ["H01-frozen"])
            self.assertEqual(check_repeat(dst), record)
            self.assertEqual(index, 80)
            with self.assertRaises(FileExistsError):
                launch(dst)
            log = dst / "receipts.jsonl"
            log.write_text(log.read_text().splitlines()[0] + "\n")
            with self.assertRaises(ValueError):
                check_repeat(dst)

    def test_interrupted_run_not_sealed(self):
        import tempfile
        from pathlib import Path
        from unittest.mock import patch

        from execute import launch

        with (
            tempfile.TemporaryDirectory() as folder,
            patch("execute.isolated", side_effect=TimeoutError),
        ):
            dst = Path(folder) / "repeat"
            with self.assertRaises(TimeoutError):
                launch(dst)
            self.assertFalse((dst / "complete.json").exists())
            self.assertTrue((dst / "start.json").exists())


if __name__ == "__main__":
    unittest.main()
