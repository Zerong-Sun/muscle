import csv
import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
BASE = HERE / "results/2026-12-30"


class Durability(unittest.TestCase):
    def test_query_provenance_and_replay(self):
        with tempfile.TemporaryDirectory() as td:
            old = BASE / "analysis"
            new = Path(td) / "scores"
            subprocess.run(
                [
                    sys.executable,
                    "-B",
                    str(HERE / "audit.py"),
                    "--dest",
                    str(new),
                    "--previous",
                    str(old),
                ],
                check=True,
            )
            self.assertEqual(
                json.loads((new / "decision.json").read_text()),
                json.loads((old / "decision.json").read_text()),
            )
            for file in ["frames.csv", "shots.csv"]:
                a = (new / file).read_text().splitlines()
                b = (old / file).read_text().splitlines()
                for x, y in zip(csv.DictReader(a), csv.DictReader(b), strict=True):
                    for k, v in x.items():
                        if v != y[k]:
                            self.assertAlmostEqual(float(v), float(y[k]), places=9)

    def test_contact_confirmation(self):
        with (BASE / "analysis/frames.csv").open() as f:
            rows = list(csv.DictReader(f))
        self.assertEqual(len(rows), 450)
        for arm in ("conditional", "open", "direct"):
            for i in range(3):
                data = [v for v in rows if v["arm"] == arm and int(v["rep"]) == i]
                self.assertEqual([int(v["time_fs"]) for v in data], list(range(100, 5001, 100)))
                ok = np.array([v["closed"] == "True" for v in data])
                self.assertFalse(ok[-3:].all() or ok[-10:].all())
                self.assertEqual(ok[:3].all(), arm == "conditional")
                self.assertTrue(
                    all(float(v["contact"]) >= 0.4 for v in data if v["closed"] == "True")
                )

    def test_exported_coordinates(self):
        subprocess.run([sys.executable, "-B", str(HERE / "export.py"), "--check"], check=True)
        for name, n, count in [("adk-conditioned", 4, 3341), ("1kwgA03-path1", 5, 799)]:
            rows = (HERE / "examples" / (name + ".pdb")).read_text().splitlines()
            self.assertEqual(rows.count("ENDMDL"), n)
            self.assertEqual(sum(lin.startswith(("ATOM", "HETATM")) for lin in rows), n * count)


if __name__ == "__main__":
    unittest.main()
