"""Offline regression tests for scheduling, aggregation and negative controls."""

import copy
import json
import unittest
from collections import defaultdict
from zipfile import ZipFile

import numpy as np
import replay as r
import report
import sustained
from batch import buckets


class Replay(unittest.TestCase):
    def test_same_work_and_reverse(self):
        for stage in ("X02", "X03", "X04", "X05"):
            plan = list(r.jobs(stage))
            cfg = r.CONFIG[stage]
            for eng in cfg.get("engines", ["stock"]):
                by_block = []
                for block in (1, 2):
                    jobs = report.select(plan, engine=eng, block=block)
                    by_block.append([row["mode"] for row in jobs])
                    for arm in cfg["arms"]:
                        cases = [
                            tuple(pair)
                            for row in jobs
                            if row["mode"] == arm
                            for pair in row["tasks"]
                        ]
                        assert len(cases) == len(set(cases))
                        if arm == "cold":
                            baseline = sorted(cases)
                        else:
                            self.assertEqual(sorted(cases), baseline)
                self.assertEqual(by_block[0], by_block[1][::-1])

    def test_size_control(self):
        self.assertNotEqual(buckets("mixed"), buckets("bucket"))
        for mode in ("mixed", "bucket"):
            self.assertEqual([len(f) for f in buckets(mode)], [3, 2])
            self.assertEqual(sorted(sum(buckets(mode), [])), sorted(r.NAMES))

    def test_separate_random_streams(self):
        streams = set()
        for stage in ("R01", "X02", "X03", "X05"):
            current = [
                seed
                for job in r.jobs(stage)
                if job["mode"] in ("cold", "reference")
                for _, seed in job["tasks"]
            ]
            self.assertEqual(len(set(current)), 20)
            self.assertFalse(set(current) & streams)
            streams.update(current)

    def test_repeat_and_changed_force(self):
        with ZipFile(r.LEGACY / "S06/raw.zip") as z:
            rec = json.loads(z.read("000/meta.json"))["replicas"][0]
        alt = copy.deepcopy(rec)
        alt["warm"]["f"] = "broken"
        groups = {
            ("stock", 1, "cold", "protein"): [(rec, None, 1)],
            ("stock", 1, "batch", "protein"): [(alt, None, 1)],
        }
        table = defaultdict(list)
        r.compare("test", groups, table)
        self.assertEqual(table["isolation"][0]["output"], 1)
        self.assertEqual(table["isolation"][0]["matched"], 0)

    def test_guard_does_not_accept_loss_of_samples(self):
        with self.assertRaises(AssertionError):
            report.check([dict(x=1)], [])
        with self.assertRaises(AssertionError):
            report.check([dict(x=1)], [dict(x=2)])

    def test_paired_resample(self):
        a = np.arange(1, 11).reshape(5, 2)
        for grouping in (True, False):
            sample = report.resample(grouping, 2)
            self.assertTrue(np.all(sample(a) - sample(a) == 0))
            np.testing.assert_allclose(sample(a * 2), 2 * sample(a))
        self.assertEqual(len(set(report.family_ids())), 4)
        np.testing.assert_allclose(report.boot_ratio(a, 0.75 * a), [25, 25])

    def test_real_archive(self):
        ref = r.load_refs()
        with ZipFile(r.LEGACY / "S06/raw.zip") as z:
            record = json.loads(z.read("000/meta.json"))
            n = record["domain"]
            start = {n: r.read_npz(z, n + ".npz")["xyz"]}
            row = record["replicas"][0]
            ca = r.validate_replica(z, row, n, ref, 50, start, "X01")
            self.assertEqual(ca.shape, (50, len(ref[n + "_ca"]), 3))
            bad = copy.deepcopy(row)
            bad["observations"][0][2] = 0.1
            with self.assertRaises(AssertionError):
                r.validate_replica(z, bad, n, ref, 50, start, "X01")

    def test_energy_slope_units(self):
        t = np.arange(0, 1000.5, 0.5)
        s = r.drift(t, 1.23 - 0.002 * t)
        self.assertAlmostEqual(s["slope_kJ_mol_ns"], -2.0)
        self.assertAlmostEqual(s["absolute_kJ_mol_ns"], 2.0)
        self.assertAlmostEqual(s["detrended_rms_kJ_mol"], 0.0)

    def test_missing_blocks_and_isolation(self):
        cases = [dict(domain=n, block=b) for n in r.NAMES for b in (1, 2)]
        with self.assertRaises(AssertionError):
            report.qualification("X05", "parallel", 20, [], cases)
        with self.assertRaises(AssertionError):
            report.qualification("X05", "cold", 20, [], cases[:-1])
        with self.assertRaises(AssertionError):
            report.qualification("X05", "cold", 20, [], cases[:-1] + cases[:1])
        self.assertTrue(report.qualification("X05", "cold", 20, [], cases))

    def test_frozen_long_pair(self):
        import marathon
        import persistence

        selected = "z24_r675_mid_p28"
        jobs = list(marathon.jobs(selected))
        self.assertEqual([x["seed"] for x in jobs], [101, 101, 202, 202])
        self.assertEqual([x["engine"] for x in jobs], ["v16", selected, selected, "v16"])
        self.assertTrue(all((x["steps"], x["stride"]) == (500000, 250) for x in jobs))
        with self.assertRaises(AssertionError):
            persistence.check_kernel(selected, b"BCC rect 32 30 24 0.7 -848120")
        with self.assertRaises(AssertionError):
            persistence.check_kernel("v16", b"V14 5 42 40 36")

    def test_unseen_seeds_and_order(self):
        plan = list(sustained.jobs("q90"))
        self.assertEqual(len(plan), 8)
        self.assertEqual([entry["arm"] for entry in plan[::2]], ["v16", "q90", "v16", "q90"])
        for phase in ("tune", "confirm"):
            self.assertFalse(set(sustained.SEEDS) & set(sustained.kernel.SCHEDULE[phase]))


if __name__ == "__main__":
    unittest.main()
