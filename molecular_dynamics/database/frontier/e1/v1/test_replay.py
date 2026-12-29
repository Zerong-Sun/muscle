"""Fast checks against captured failures, a changed ledger and invalid cost claims."""

import tempfile
import unittest
from pathlib import Path

from aggregate import interval
from analyze import STAGES, collect, save_or_check
from mirror import jobs


class ReplayTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.t = collect(stages=STAGES[:3])

    def test_checkpoint_failure_is_visible_and_excluded(self):
        self.assertEqual(
            [(r["stage"], r["slot"]) for r in self.t["profile"] if r["rc"]], [("S02", 3)]
        )
        negative = [r for r in self.t["isolation"] if r["stage"] == "S02"]
        self.assertEqual(sum(r["xyz"] for r in negative), 1)
        self.assertTrue(all(r["stage"] != "S02" for r in self.t["comparisons"]))

    def test_freeze_isolates_start_changes(self):
        for stage, count in [("S01", 0), ("S03", 30)]:
            rows = [r for r in self.t["isolation"] if r["stage"] == stage]
            self.assertEqual(sum(r["all_hashes"] for r in rows), count)
            self.assertEqual(sum(r["start_x"] for r in rows), count)
        self.assertTrue(
            all(r["candidate_s_per_matched_qualified_batch"] is None for r in self.t["comparisons"])
        )

    def test_missing_results_do_not_pass(self):
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            results = {"costs": self.t["costs"]}
            save_or_check(results, root, True)
            path = root / "costs.csv"
            path.write_text(path.read_text().splitlines()[0] + "\n")
            with self.assertRaises(AssertionError):
                save_or_check(results, root)

    def test_elapsed_total_is_not_an_average_of_percentages(self):
        result = interval([1.0, 9.0], [0.5, 9.0])
        self.assertAlmostEqual(result["saving_pct"], 5.0)
        self.assertLessEqual(result["low95_pct"], 5.0)
        self.assertGreaterEqual(result["high95_pct"], 5.0)

    def test_reversed_schedule_includes_each_seed_twice(self):
        rows = list(jobs())
        self.assertEqual(len(rows), 27)
        for engine in ("v16", "loop", "stock"):
            ids = [s for r in rows if r["engine"] == engine for s in r["seeds"]]
            self.assertEqual(sorted(ids), sorted(list(range(33101, 33107)) * 2))


if __name__ == "__main__":
    unittest.main()
