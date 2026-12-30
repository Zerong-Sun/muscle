"""No GPU, no temporary files. Invoke directly or through unittest discovery."""

import sys
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np


def local_modules():
    with patch.dict(sys.modules), patch.object(sys, "path", sys.path.copy()):
        for name in ("precision", "audit", "design", "experiment"):
            sys.modules.pop(name, None)
        sys.path.insert(0, str(Path(__file__).resolve().parent))
        import precision

        return precision, precision.audit, precision.audit.exp, sys.modules["design"]


diagnostic, a, e, design = local_modules()


class VillinV5Tests(unittest.TestCase):
    def setUp(self):
        self.enterContext(patch.dict(sys.modules, design=design))
        self.enterContext(patch.object(sys, "path", sys.path.copy()))

    def test_independent_strata_and_ties(self):
        v = np.zeros((4, 4))
        v[:, 3] = [0.1, 0.3, 0.2, 0.4]
        patterns = set()
        for b in range(24, 72):
            w = e.select(v, b, 0)
            patterns.add(tuple(w))
            self.assertEqual(w[1] + w[3], 2)
            self.assertEqual(w[0] + w[2], 2)
            np.testing.assert_array_equal(np.sort(w), [0, 0, 2, 2])
        self.assertEqual(len(patterns), 4)
        self.assertEqual(e.select(np.ones_like(v), 25, 1)[:2].sum(), 2)
        v[0, 0] = np.nan
        with self.assertRaises(ValueError):
            e.select(v, 24, 0)

    def test_known_prefix_and_all_continuation_lotteries(self):
        s = a.metrics(e.OUT)
        ref = np.load(e.RAW / "start.npz")["explicit"][s.ca_index()]
        x = np.tile(ref, (1, 1, 4, 10, 1, 1))
        x[0, 0, 0, 1] *= 1.1
        x[0, 0, 1, 5] *= 1.2
        x[0, 0, 2, 8] *= 1.08
        x[0, 0, 3, 9] *= 1.15
        truth = s.indicators(x[0, 0], ref)
        estimates = []
        for i in (0, 1):
            for j in (2, 3):
                w = np.zeros((1, 1, 4), int)
                w[0, 0, [i, j]] = 2
                # Replicate the same quartet to match the study layout.
                partial = x.copy()
                observed = np.zeros_like(truth)
                observed[[i, j]] = truth[[i, j]]
                partial[0, 0, [1 - i, 5 - j], 4:] = np.nan
                packet = dict(
                    w=np.tile(w, (48, 2, 1)),
                    x=np.tile(partial, (48, 2, 1, 1, 1, 1)),
                    vals=np.tile(observed, (48, 2, 1, 1)),
                )
                out = a.increment(s, packet, ref)
                self.assertAlmostEqual(out[0, 3], 0.25)
                estimates.append(out[0])
        np.testing.assert_allclose(np.mean(estimates, axis=0), truth.mean(0), atol=1e-12)

    def test_tampered_initial_state(self):
        ini = {
            tuple(int(r[k]) for k in ("block", "water", "draw")): r
            for r in e.rows(e.OUT / "initial.csv")
        }
        row = ini[(24, 0, 0)]
        for key in ("state", "v_hash", "pos", "seed"):
            with patch.dict(row, {key: "invalid"}):
                result = a.check_initial(e.OUT, "screen", ini)
                self.assertEqual(result[key], 1)
                self.assertEqual(sum(result.values()), 1)

    def test_measured_gate_and_clocks(self):
        verdict = a.verify()
        self.assertTrue(verdict["all_pairs_match"])
        self.assertFalse(verdict["acceptable"])
        self.assertEqual(
            (verdict["direct_hits"], verdict["retained_hits"], verdict["reference_hits"]),
            (89, 43, 261),
        )
        gated = [
            r["metric"]
            for r in e.rows(a.RESULT / "gates.csv")
            if r["absolute_pass"] != "True" or r["noninferior"] != "True"
        ]
        self.assertEqual(gated, ["hit_cdf"])
        paid = e.read(a.RESULT / "costs.json")
        for arm in ("direct", "screen"):
            self.assertAlmostEqual(
                paid[arm + "_s"],
                sum(paid["cold_process_s"][arm])
                + paid["preparation_s"]
                + paid["controller_s"]
                + paid["common_analysis_s"]
                + paid[arm + "_analysis_s"],
            )
        self.assertEqual(diagnostic.diagnose(), e.read(e.HERE / "precision.json"))


if __name__ == "__main__":
    unittest.main()
