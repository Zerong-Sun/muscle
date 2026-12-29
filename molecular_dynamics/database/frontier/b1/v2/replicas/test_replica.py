"""Independent event-edge tests and a fresh offline replay."""

import math
import tempfile
import unittest
from pathlib import Path

import followup as fw
import inventory

RUN = fw.BASE / "results/2026-12-29"


def edge(x, cut):
    def log(q):
        return fw.visits.label(q, 0.6, 0.1, 3, 1)[1]

    return fw.visit_delta(log(x[:cut]), log(x), cut, len(x))


class TailTests(unittest.TestCase):
    def test_switch_on_first_added_frame(self):
        e = edge([-1, -1, -1, 1, 1, 1], 3)
        self.assertEqual((e["exit_ordinal"], e["revised_duration_ns"], e["switches"]), (3, 3, 1))
        self.assertEqual(e["original_lower_ns"], 2)
        self.assertEqual(e["revisits"], 0)

    def test_pending_visit_crosses_cut(self):
        e = edge([0, -1, -1, -1, -1], 3)
        self.assertEqual((e["confirmations"], e["pending_backfills"]), (1, 1))
        self.assertIsNone(e["original_exit_seen"])

    def test_unresolved_and_revisit(self):
        e = edge([-1] * 9, 4)
        self.assertFalse(e["original_exit_seen"])
        self.assertEqual(e["revised_duration_ns"], 8)
        e = edge([-1] * 4 + [1] * 3 + [-1] * 3, 4)
        self.assertEqual((e["switches"], e["revisits"]), (2, 1))

    def test_additional_match_requires_review(self):
        x = dict(
            record_id="other",
            temperature_K=348,
            kind="segment",
            force_field="CHARMM22*",
            solvent="TIP3P",
            protocol="ACEMD",
            frames=400,
            save_interval_ps=1000,
            continuous=True,
        )
        with self.assertRaises(ValueError):
            inventory.reason(x)
        self.assertEqual(inventory.reason(x | {"frames": 50}), "window_differs")

    def test_saved_and_rerun(self):
        saved = RUN / "01-tail"
        log = fw.read(saved / "run.json")
        self.assertEqual(log["code"], fw.f.checksum(fw.BASE / "followup.py"))
        with tempfile.TemporaryDirectory() as temp:
            fresh = Path(temp) / "tail"
            fw.main(fresh)
            for filename, sha in log["files"].items():
                self.assertEqual(fw.f.checksum(saved / filename), sha)
                if filename == "costs.csv":
                    continue
                for row, check in zip(
                    fw.table(saved / filename), fw.table(fresh / filename), strict=True
                ):
                    self.assertEqual(row.keys(), check.keys())
                    for k in row:
                        if row[k] != check[k]:
                            self.assertTrue(
                                math.isclose(
                                    float(row[k]), float(check[k]), rel_tol=1e-9, abs_tol=1e-10
                                ),
                                k,
                            )
            with self.assertRaises(FileExistsError):
                fw.main(fresh)
            inventory.main(Path(temp) / "sources")
            audit = fw.read(RUN / "02-source/run.json")
            self.assertEqual(fw.f.checksum(fw.BASE / "inventory.py"), audit["code"])
            self.assertEqual(fw.f.checksum(Path(temp) / "sources/screen.csv"), audit["screen"])
            self.assertEqual(fw.f.checksum(RUN / "02-source/screen.csv"), audit["screen"])
            self.assertEqual(fw.read(Path(temp) / "sources/run.json")["inputs"], audit["inputs"])
        changes = [r for r in fw.table(saved / "continuations.csv") if r["window"] == "extended"]
        self.assertEqual(sum(int(r["extra_frames"]) for r in changes), 260)
        self.assertEqual(sum(r["original_exit_seen"] == "True" for r in changes), 2)
        self.assertEqual(sum(int(r["pending_backfills"]) for r in changes), 1)
        self.assertTrue(
            all(
                r["decision"] == "continuous_only" and r["passes_all"] == "False"
                for r in fw.table(saved / "decisions.csv")
            )
        )


if __name__ == "__main__":
    unittest.main()
