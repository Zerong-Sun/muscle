"""Standalone V11 replay; the generation program itself does not load V8 outputs."""

import sys
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np


def isolated():
    with patch.dict(sys.modules), patch.object(sys, "path", sys.path.copy()):
        for name in ("report", "collective", "diagnostic"):
            sys.modules.pop(name, None)
        sys.path.insert(0, str(Path(__file__).resolve().parent))
        import diagnostic as diag

        return diag, diag.r, diag.model


d, r, m = isolated()


class CollectiveTests(unittest.TestCase):
    def test_training_split_and_consensus(self):
        x = np.load(m.REF)["refs"]
        dev = m.fit(x[:2])
        self.assertEqual(len(dev), 33)
        bad = x.copy()
        bad[2:] = np.nan
        self.assertEqual(dev, m.fit(bad[:2]))
        with self.assertRaises(AssertionError):
            m.fit(x)
        for item in dev[3:]:
            v = np.array(item["contrasts"])
            self.assertTrue(v[0] * v[1] > 0 and np.abs(v).min() > 0.30)
            self.assertFalse(any(i in m.v.PAIRS for i in (item["i"], item["j"])))

    def test_fresh_random_streams(self):
        def seeds(v8):
            keys = [
                v8.seed(b, arm, i, j, k) for b, arm in v8.ORDER for i, j, k in np.ndindex(4, 2, 2)
            ]
            keys.extend(v8.seed(b, "generate", 0, 2, k) for b, k in np.ndindex(4, 2))
            return set(keys)

        new = seeds(m.v)
        self.assertEqual(len(new), 136)
        self.assertFalse(new & seeds(r.old.t))

    def test_axis_and_gate(self):
        x = np.load(m.REF)["refs"][2:]
        pairs = m.contacts()
        self.assertEqual(len(pairs), 1185)
        axis = r.learn_axis(x, pairs)
        value = r.score(x, pairs, axis)
        roles = m.states(x)
        for key, goal in ((1, 1.0), (-1, 0.0)):
            self.assertAlmostEqual(
                np.mean([a[b == key].mean() for a, b in zip(value, roles, strict=True)]), goal
            )
        q = np.ones((2, 13)) * 0.5
        self.assertTrue(r.gate(True, q))
        self.assertFalse(r.gate(False, q))
        q[0, 0] = 0
        self.assertTrue(r.gate(True, q))
        q[1, -3] = 0.499
        self.assertFalse(r.gate(True, q))

    def test_verify_geometry(self):
        # Reuse the V8 all-atom checks on the fresh candidate and endpoint arrays.
        geometry = m.local("test_opening_v8")
        with patch.object(geometry.t, "OUT", m.OUT):
            geometry.OpeningTests().test_no_ca_stereo_inversion_or_severe_heavy_atom_overlap()

    def test_full_artifacts_and_forged_clock(self):
        facts = r.check()
        self.assertEqual(facts["reference"]["frames"], 1200)
        self.assertEqual(facts["v8"]["slots_final3"], 0)
        self.assertEqual(facts["direct"]["slots_final3"], 0)
        saved = m.v.read(m.HERE / "diagnostic.json")
        self.assertGreater(saved.pop("diagnostic_s"), 0)
        for field in ("leave_one_out_closed_open", "overall_by_omission"):
            np.testing.assert_allclose(d.diagnose()[field], saved[field], atol=1e-9)
        for a, b in zip(d.diagnose()["by_scale"], saved["by_scale"], strict=True):
            r.compare(a, b)
        with self.assertRaises(AssertionError):
            r.costs(
                dict(training_s=2, elapsed_s=1, ledger=[]), [], 0.1, dict(direct=0.1, generate=0.1)
            )


if __name__ == "__main__":
    unittest.main()
