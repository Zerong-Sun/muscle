"""Unittest-only V16 checks. The tests never start OpenMM or write files."""

import sys
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np


def local():
    with patch.dict(sys.modules), patch.object(sys, "path", sys.path.copy()):
        for name in ("score16", "trial16", "coverage16"):
            sys.modules.pop(name, None)
        sys.path.insert(0, str(Path(__file__).resolve().parent))
        import coverage16
        import score16

        return score16, score16.t, coverage16


s, t, coverage = local()


class Allocation(unittest.TestCase):
    def test_probabilities_and_exploration(self):
        for mode in t.MODES:
            q, p, _, winner = t.policy(np.array([-1000.0, -700.0, 700.0, 1000.0]), mode, 0)
            np.testing.assert_allclose(q @ t.INCIDENCE, p)
            self.assertAlmostEqual(p.sum(), 2)
            self.assertAlmostEqual(q.sum(), 1)
            self.assertGreaterEqual(p.min(), 0.125 - 1e-12)
            self.assertTrue((q > 0).all())
            self.assertEqual(t.INCIDENCE[winner].sum(), 2)
            if mode == "uniform":
                np.testing.assert_allclose(p, 0.5)
        np.testing.assert_allclose(t.policy(np.ones(4), "adaptive", 0)[1], 0.5)
        with self.assertRaises(AssertionError):
            t.policy(np.array([1.0, np.nan, 0.0, -1.0]), "adaptive", 0)

    def test_first_entry_exit_and_return(self):
        f = s.first_pass(np.array([1, 1, 0, 1, 0, -1, 1, 1]))
        self.assertEqual(
            (f["first_open_ps"], f["first_exit_ps"], f["first_return_ps"]), (0.1, 0.5, 0.7)
        )
        self.assertEqual(f["initial_open"], 1)
        self.assertEqual(f["exit_followup_ps"], 0.4)
        # Isolated hits do not remove right censoring; no entry means no exit risk.
        never = s.first_pass(np.array([0, 1, 0, 1]))
        self.assertEqual((never["open_censored"], never["exit_at_risk"]), (1, 0))
        self.assertEqual(never["exit_followup_ps"], "")
        right = s.first_pass(np.array([-1, 1, 1, 1, 0]))
        self.assertEqual(right["exit_at_risk"], 1)
        self.assertEqual(right["exit_censored"], 1)
        self.assertEqual(right["first_exit_ps"], "")
        self.assertAlmostEqual(right["exit_followup_ps"], 0.2)

    def test_different_physical_and_contact_failures(self):
        ok = dict(physical=1, final3=1, score_1185=0.5, score_1155=0.5, observed_open_fraction=0.75)
        for field, key in (
            ("physical", "local"),
            ("final3", "local"),
            ("score_1185", "full"),
            ("score_1155", "held"),
        ):
            bad = dict(ok)
            bad[field] = 0
            self.assertEqual(s.outcomes([ok, bad])[key], 0)
        check = s.outcomes([ok, dict(ok, score_1155=0.499)])
        self.assertEqual([check[k] for k in ("local", "full", "held")], [1, 1, 0])

    def test_blinded_coordinates_and_forged_log(self):
        # Only the candidate member of each V11 file is accessible to the reader.
        original = np.load
        seen = []

        class Restrict:
            def __init__(self, path, *args, **kwargs):
                self.handle = original(path, *args, **kwargs)

            def __enter__(self):
                return self

            def __exit__(self, *args):
                self.handle.close()

            def __getitem__(self, k):
                seen.append(k)
                if k != "candidates":
                    raise RuntimeError(k)
                return self.handle[k]

        with patch.object(np, "load", Restrict):
            self.assertEqual(t.starting_points().shape, (16, 797, 3))
        self.assertEqual(seen, ["candidates"] * 4)
        with self.assertRaises(AssertionError):
            s.job(t.OUT, -1, "tampered")

    def test_all_binary_quartets_under_both_lotteries(self):
        _, design, pairs = s.freeze_check(t.OUT)
        for code in range(16):
            records = []
            for i, row in enumerate(design):
                y = int(bool(code & (1 << (i % 4))))
                result = dict(
                    physical=y,
                    final3=y,
                    score_1185=y,
                    score_1155=y,
                    observed_open_fraction=float(y),
                )
                records.append(s.candidate(row, [result], [result, result], 1.0))
            for mode in t.MODES:
                estimate = s.enumerate_policy(mode, records, pairs)[0]
                self.assertAlmostEqual(estimate["expected_ht"], code.bit_count() / 4)
                self.assertAlmostEqual(estimate["expected_propagation_s"], 8.0)
                if mode == "uniform":
                    self.assertAlmostEqual(estimate["raw_bias"], 0.0)
                    self.assertAlmostEqual(estimate["raw_mse"], estimate["ht_variance"])

    def test_posthoc_quotas(self):
        archived = t.v.read(t.HERE / "coverage.json")
        self.assertGreater(archived.pop("separate_analysis_s"), 0)
        observed = coverage.compare(t.rows(s.RESULT / "candidates.csv"))
        for k in ("actual_by_slot", "mode"):
            self.assertEqual(observed[k], archived[k])
        for k, v in observed["equal_rows_and_columns"].items():
            self.assertAlmostEqual(v, archived["equal_rows_and_columns"][k])

    def test_archive_and_linkage(self):
        verdict = s.verify()
        self.assertEqual(verdict["long_steps"], 64000)
        self.assertFalse(verdict["supports_100x"])
        pre = t.rows(t.OUT / "design.csv")
        complete = t.rows(s.RESULT / "candidates.csv")
        segments = t.rows(s.RESULT / "segments.csv")
        self.assertEqual(len(complete), 16)
        self.assertEqual(len(segments), 48)
        for a, b in zip(pre, complete, strict=True):
            self.assertTrue(all(b[k] == v for k, v in a.items()))
            c = [r for r in segments if r["candidate_id"] == a["candidate_id"]]
            self.assertEqual(sorted(r["phase"] for r in c), ["pilot", "validation", "validation"])
        fees = s.v.read(s.RESULT / "costs.json")
        for mode in t.MODES:
            self.assertEqual(sum(int(r["pick_" + mode]) for r in complete), 8)
            self.assertAlmostEqual(fees["all_s"] - fees[mode + "_s"], fees[mode]["not_selected_s"])


if __name__ == "__main__":
    unittest.main()
