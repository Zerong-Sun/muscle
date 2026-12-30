"""Read-only CPU replay. Use python -B test_villin_v1.py, with assertions enabled."""

import csv
import io
import sys
import unittest
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path
from unittest.mock import patch

import numpy as np


def load_local_analysis():
    # Other experiments also have files called study.py and analyze.py.
    spec = spec_from_file_location("villin_v1_analysis", Path(__file__).with_name("analyze.py"))
    module = module_from_spec(spec)
    with patch.dict(sys.modules), patch.object(sys, "path", sys.path.copy()):
        sys.modules.pop("study", None)
        spec.loader.exec_module(module)
    return module


a = load_local_analysis()
s = a.s
RESULTS = s.OUT.with_name("Analysis")


def read_rows(path):
    with path.open() as stream:
        return list(csv.DictReader(stream))


class VillinV1Tests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        initial, mass = s.anchors()
        cls.ca = s.ca_index()
        cls.ref = initial[cls.ca]
        cls.sigma = np.sqrt(0.00831446261815324 * 300 / mass)
        cls.packet, _ = s.validate_archive(s.OUT / "joint-0/pair-00.npz")

    def test_first_hit_is_counted_once_and_unresolved_remains(self):
        x = np.tile(self.ref, (2, 10, 1, 1))
        x[0, [2, 6]] *= 1.1
        x += np.arange(10)[None, :, None, None]
        y, native = s.observables(x, self.ref)
        self.assertEqual(native, 41)
        np.testing.assert_array_equal(y[0, :10], [0, 0] + [1] * 8)
        np.testing.assert_array_equal(y[1, :10], np.zeros(10))
        np.testing.assert_array_equal(y[:, -1] - y[:, 9], [0, 1])

    def test_shared_prefix_contributions_and_increment(self):
        # Repeated and dropped parents. One dropped parent already hit.
        prefix = np.tile(self.ref, (4, 5, 1, 1))
        prefix[[0, 3], 2] *= 1.1
        parents = np.array([0, 0, 1, 2])
        tail = np.tile(self.ref, (4, 5, 1, 1))
        scores, _ = s.observables(np.concatenate((prefix[parents], tail), axis=1), self.ref)
        packet = dict(
            prefix=prefix,
            parent=parents,
            scores=scores,
            group_weight=np.array([1 / 6, 1 / 6, 1 / 6, 1 / 2]),
            ratio=np.array([0.5, 1, 1, 1.5]),
        )
        raw, roots = a.estimate(packet, self.ref, "raw")
        np.testing.assert_allclose(roots, [1 / 4, 1 / 6, 3 / 4, 0])
        self.assertAlmostEqual(raw[9], 1 / 4)
        self.assertAlmostEqual(raw[-1], 7 / 6)
        omitted, _ = a.estimate(packet, self.ref, "no_c1")
        self.assertAlmostEqual(omitted[9], 1 / 3)
        delta, _ = a.estimate(packet, self.ref, "increment")
        np.testing.assert_allclose(delta[:10], [0, 0] + [0.5] * 8)
        self.assertAlmostEqual(delta[-1], 1)

    def test_stratified_allocation(self):
        for arm in ("small", "joint"):
            n = 2 * s.ARMS[arm]
            parents, w = s.allocate(np.arange(n), arm, 0)
            high = parents >= n // 2
            self.assertEqual(high.sum(), n * 3 // 4)
            self.assertEqual(len(np.unique(parents)), n * 3 // 4)
            self.assertAlmostEqual(w[high].sum(), 0.5)
            self.assertAlmostEqual(w[~high].sum(), 0.5)

    def test_refresh_likelihood_from_both_densities(self):
        unit = s.direction(self.packet["prefix"][0, -1], self.ref, self.sigma[self.ca])
        self.assertAlmostEqual(np.linalg.norm(unit), 1)
        shifts = set()
        for seed in range(12):
            v, shifted, z, ratio = s.refresh("joint", seed, unit, self.ca, self.sigma)
            shifts.add(shifted)
            recovered = np.sum(unit * v[self.ca] / self.sigma[self.ca, None])
            self.assertAlmostEqual(recovered, z)
            target = np.exp(-(z**2) / 2)
            proposal = 0.5 * (target + np.exp(-((z - 1) ** 2) / 2))
            self.assertAlmostEqual(ratio * proposal, target)
        self.assertEqual(shifts, {0, 1})

    def test_reject_mutated_archives_in_memory(self):
        for key in ("ratio", "parent", "group_weight", "scores"):
            packet = dict(self.packet)
            packet[key] = packet[key].copy()
            packet[key].flat[0] += 1
            buf = io.BytesIO()
            np.savez(buf, **packet)
            buf.seek(0)
            with self.subTest(key=key), self.assertRaises(AssertionError):
                s.validate_archive(buf)
        for key in ("refresh_seed", "root_seed", "shift"):
            packet = dict(self.packet)
            packet[key] = packet[key].copy()
            packet[key][0] += 1
            with self.subTest(key=key), self.assertRaises(AssertionError):
                a.replay(packet, "joint", 0, self.ca, self.ref, self.sigma)

    def test_quality_requires_weight_and_accuracy(self):
        ref = np.zeros((48, 13))
        for ess, maximum, passed in ((0.4, 5, True), (0.399, 5, False), (0.4, 5.01, False)):
            ref[:, -1] = 1.0
            stats = dict(ess_frac=ess, max_relative=maximum)
            a.compare(ref, ref, stats)
            self.assertEqual(stats["quality"], passed)
        bad = ref.copy()
        bad[:, 11] = 0.021
        a.compare(bad, ref, stats := dict(ess_frac=1.0, max_relative=1.0))
        self.assertFalse(stats["quality"])
        self.assertAlmostEqual(stats["upper"], 1.05)

    def test_full_cpu_replay_and_measured_costs(self):
        wall = a.verify(s.OUT)
        clock = a.read(RESULTS / "timing.json")
        summary = {r["label"]: r for r in read_rows(RESULTS / "summary.csv")}
        ref = None
        for label in [*s.ARMS, "no_c1", "increment"]:
            arm, mode = (label, "raw") if label in s.ARMS else ("joint", label)
            v, stats = a.load(s.OUT, wall, arm, mode)
            recorded = read_rows(RESULTS / label / "pairs.csv")
            np.testing.assert_array_equal([int(r["pair"]) for r in recorded], np.arange(48))
            np.testing.assert_allclose(v, [[float(r[k]) for k in a.NAMES] for r in recorded])
            if label == "ref":
                ref = v
                self.assertEqual(stats["raw_hits"], 46)
            else:
                errors = a.compare(v, ref, stats)
                saved = read_rows(RESULTS / label / "errors.csv")
                for row, obs in zip(errors, saved, strict=True):
                    self.assertEqual(row["name"], obs["name"])
                    for name in ("reference", "estimate", "delta", "lo", "hi", "tolerance"):
                        self.assertAlmostEqual(float(obs[name]), row[name])
                self.assertAlmostEqual(stats["upper"], float(summary[label]["upper"]))
                self.assertEqual(stats["quality"], label in ("direct", "no_c1", "increment"))
            for field in ("ess_frac", "max_relative", "n", "distinct", "raw_hits"):
                self.assertAlmostEqual(stats[field], float(summary[label][field]))
            total = sum(stats["block_s"]) + clock[label]["audit_s"]
            self.assertAlmostEqual(total, float(summary[label]["total_s"]))
            self.assertAlmostEqual(total, clock[label]["total_s"])
        for arm in ("joint", "small"):
            actual = a.ratios(clock["direct"], clock[arm])
            np.testing.assert_allclose(
                actual, [float(summary[arm][k]) for k in ("time_ratio", "low", "high")]
            )
            self.assertLess(actual[1], 100)
            self.assertEqual(summary[arm]["qualifies_100x"], "False")


if __name__ == "__main__":
    unittest.main()
