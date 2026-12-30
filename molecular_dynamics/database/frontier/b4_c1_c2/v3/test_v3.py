"""Unit tests using public, synthetic coordinates and the frozen V3 archive."""

import csv
import io
import sys
import tempfile
import unittest
from contextlib import redirect_stdout
from importlib import import_module
from itertools import product
from pathlib import Path
from unittest.mock import patch

import numpy as np


def local_modules():
    # Several sibling studies use the same module names.
    with patch.dict(sys.modules), patch.object(sys, "path", sys.path.copy()):
        sys.path.insert(0, str(Path(__file__).resolve().parent))
        names = ("study", "score", "diagnostics")
        for key in names:
            sys.modules.pop(key, None)
        return tuple(import_module(key) for key in names)


s, score, diagnostics = local_modules()


class Geometry(unittest.TestCase):
    def test_wrapping_and_tangent(self):
        x = np.array([[0.0, 1.0, 0.0], [0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 0.0, 1.0]])
        self.assertAlmostEqual(s.chi(x), 90.0)
        t = s.tangent(x, np.arange(4), -1)
        self.assertAlmostEqual(np.linalg.norm(t), 1.0)
        x[3] += t * 1e-3
        self.assertLess(s.chi(x), 90.0)
        np.testing.assert_array_equal(s.wrap(np.array([-540, 540, 181])), [-180, -180, -179])

    def test_all_sites_and_sign(self):
        idx, labels = s.index()
        with np.load(s.SOURCE / "start.npz") as inp:
            initial = inp["explicit"]
        self.assertEqual(30, len(labels))
        self.assertTrue((s.origin(initial, idx) >= 0).all())
        for bond in idx:
            pos = initial.copy()
            t = s.tangent(initial, bond, 1)
            pos[bond[-1]] += t * 1e-6
            self.assertGreater(s.wrap(s.chi(pos[bond]) - s.chi(initial[bond])), 0)

    def test_no_cross_site_stitching(self):
        x = np.full((2, 5, 2), -60.0)
        x[0, 0:2, 0] = 60.0
        x[0, 2:, 1] = [60, 60, 180]
        x[1, 2:, 0] = [-179.0, 178.0, -179.0]
        hits = s.confirmations(s.destination(x, np.array([0, 0])))
        self.assertFalse(hits[0].any())
        self.assertEqual(np.argwhere(hits[1]).tolist(), [[4, 0]])

    def test_cross_segment_and_preconfirmation_not_counted_twice(self):
        with np.load(s.SOURCE / "start.npz") as inp:
            ref = inp["explicit"][s.ca_index()]
        pre = np.full((4, 10, 1), -60.0)
        pre[0, -4:] = 60.0
        pre[2, -2:] = 180.0
        post = np.full_like(pre, -60.0)
        post[:2] = 60.0
        post[2, 0] = -179.0
        post[3] = 180.0
        x = dict(
            pre=pre,
            post=post,
            group=np.array([1 / 6] * 3 + [0.5]),
            parent=np.array([0, 0, 2, 3]),
            ratio=np.ones(4),
            ca=np.tile(ref, (4, 1, 1)),
        )
        source = np.array([0])
        obs, _, _ = s.estimate(x, source, ref)
        rows = score.first_passage(x, source, obs, 3)
        self.assertEqual([a[2] for a in rows], [9, 11, 13])
        self.assertAlmostEqual(obs[8], 0.25)
        self.assertAlmostEqual(obs[10], 0.25 + 1 / 6)
        self.assertAlmostEqual(obs[19], 0.25 + 1 / 6 + 0.5)


class Statistics(unittest.TestCase):
    def test_branch_expectation(self):
        totals = np.zeros(4)
        for rep in range(2048):
            parent, w = s.allocate("joint", rep, 0, np.array([3.0, 2.0, 0.0, 1.0]))
            np.add.at(totals, parent, w)
            self.assertEqual(len(set(parent)), 3)
            self.assertAlmostEqual(sum(w[:3]), 0.5)
        np.testing.assert_allclose(totals / 2048, 0.25, atol=0.025)

    def test_normal_density_ratio_moments(self):
        values = []
        for k in range(15000):
            _, _, z, w = s.draw(k, 1, 0, np.array([1.0, 0.0, 0.0]), True)
            values.append((w, z * w, z * z * w, z))
        a, b, c, d = np.mean(values, axis=0)
        np.testing.assert_allclose([a, b, c, d], [1, 0, 1, 0.5], atol=0.04)

    def test_null_and_effect(self):
        ref = np.zeros((15, 23))
        mix = np.ones((100, 15)) / 15
        self.assertEqual(score.simultaneous(ref, ref, mix)[4], 0)
        test = ref.copy()
        test[:, 20] = 0.005
        self.assertGreater(score.simultaneous(test, ref, mix)[4], 1)
        np.testing.assert_allclose(score.speed([1, 2, 3], [1, 2, 3], 0.05), 1)


class Archives(unittest.TestCase):
    def test_replay(self):
        old = s.OUT / "analysis"
        official = s.read(old / "decision.json")
        for name, sha in official["files"].items():
            self.assertEqual(sha, s.digest(old / name))
        with tempfile.TemporaryDirectory(dir=s.HERE) as scratch:
            current = Path(scratch) / "replay"
            with redirect_stdout(io.StringIO()):
                score.audit(s.OUT, current, score.perf_counter())
            restored = s.read(current / "decision.json")
            for key in ("ref_hits", "ref_censored", "support", "comparable"):
                self.assertEqual(restored[key], official[key])
            for name in official["files"]:
                with (old / name).open() as a, (current / name).open() as b:
                    for x, y in zip(csv.reader(a), csv.reader(b), strict=True):
                        for f, g in zip(x, y, strict=True):
                            if f != g:
                                np.testing.assert_allclose(
                                    float(f), float(g), atol=1e-10, rtol=1e-10
                                )

    def test_centered_diagnostic(self):
        mass = np.array([0.4, 1.1, 1.3, 1.4, 1.6])
        y = np.column_stack([0.2 * mass, 0.9 * mass, mass])
        np.testing.assert_allclose(diagnostics.centers(y), [0.2, 0.9])
        saved = s.read(s.OUT / "diagnostics.json")
        result = diagnostics.analyze()
        for arm in s.ARMS:
            for key in saved[arm]:
                if key == "time_s":
                    self.assertEqual(result[arm][key], saved[arm][key])
                else:
                    np.testing.assert_allclose(result[arm][key], saved[arm][key])

    def test_release(self):
        decision = s.read(s.OUT / "analysis/decision.json")
        self.assertEqual(decision["inputs"]["program"], s.digest(s.HERE / "score.py"))
        self.assertEqual(decision["inputs"]["wall"], s.digest(s.OUT / "wall.json"))
        wall = s.read(s.OUT / "wall.json")
        blocks = [(r["arm"], r["block"]) for r in wall["ledger"]]
        self.assertEqual(sorted(blocks), sorted(product(s.ARMS, range(3))))
        if not decision["comparable"]:
            self.assertIsNone(decision["ratio"])
            self.assertFalse(decision["hundred"])


if __name__ == "__main__":
    unittest.main()
