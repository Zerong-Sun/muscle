"""Offline AdK V10 verification. The CPU replay only writes into a temporary directory."""

import csv
import hashlib
import importlib.util
import json
import os
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np

HERE = Path(__file__).resolve().parent
RESULT = HERE / "results/2026-12-30"
V6 = HERE.parent / "v6"
MODES = ("open", "conditional")
spec = importlib.util.spec_from_file_location("adk_v10_generator", HERE / "generate.py")
gen = importlib.util.module_from_spec(spec)
spec.loader.exec_module(gen)


def read(path):
    return json.loads(path.read_text())


def rows(path):
    with path.open() as file:
        return list(csv.DictReader(file))


def ca(path):
    return (
        np.array(
            [
                [float(line[i : i + 8]) for i in (30, 38, 46)]
                for line in path.read_text().splitlines()
                if line.startswith("ATOM") and line[12:16].strip() == "CA"
            ]
        )
        / 10
    )


def replay(target):
    env = dict(
        os.environ,
        VECLIB_MAXIMUM_THREADS="1",
        OPENBLAS_NUM_THREADS="1",
        OMP_NUM_THREADS="1",
        PYTHONDONTWRITEBYTECODE="1",
    )
    return subprocess.run(
        [
            sys.executable,
            "-B",
            str(HERE / "score.py"),
            "--root",
            str(target),
            "--previous",
            str(RESULT),
        ],
        capture_output=True,
        text=True,
        env=env,
    )


class AdKReproduction(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.a = ca(V6 / "input/4AKE.pdb")
        cls.b = ca(V6 / "input/1AKE.pdb")

    def test_open_generation_needs_no_reference(self):
        with (
            patch.object(Path, "read_text", side_effect=AssertionError("unexpected PDB read")),
            patch.dict(os.environ, V10_MODE="open"),
        ):
            self.assertEqual(gen.profile(self.a, "open")[0].shape, (3, 214))
            paths = gen.paths(self.a)
        with np.load(RESULT / "open/proposals.npz") as z:
            np.testing.assert_allclose(z["curves"], paths, rtol=1e-8, atol=1e-8)

    def test_sixteen_distances_and_jacobian(self):
        c, _, start, end = gen.profile(self.a, "conditional")
        self.assertEqual(c.shape, (16, 214))
        np.testing.assert_allclose(c.sum(1), 0, atol=1e-14)
        target = np.linalg.norm(c @ self.b, axis=1)
        np.testing.assert_allclose(
            end, start + np.array([0.85, 0.95, 1.0, 1.05])[:, None] * (target - start)
        )
        rng = np.random.default_rng(12)
        v = rng.normal(size=self.a.shape)
        h = 1e-5
        gradient = gen.distances(c, self.a)[1]
        fd = (gen.distances(c, self.a + h * v)[0] - gen.distances(c, self.a - h * v)[0]) / (2 * h)
        np.testing.assert_allclose(gradient @ v.ravel(), fd, atol=1e-9)

    def test_selection_and_paths(self):
        for mode in MODES:
            folder = RESULT / (mode + "-analysis")
            with np.load(RESULT / mode / "proposals.npz") as z:
                chosen, p = gen.lottery(z["scores"])
                self.assertTrue((p >= 0.125).all())
                np.testing.assert_allclose(p.reshape(3, 4).sum(1), 1)
                np.testing.assert_array_equal(z["chosen"], chosen)
            shots = rows(folder / "jump-shots.csv")
            winners = rows(folder / "paths.csv")
            self.assertEqual(len(winners), 3)
            self.assertEqual(len(shots), 12)
            for n, r in zip(chosen, winners, strict=True):
                self.assertEqual(int(r["path"]), n)
                self.assertAlmostEqual(float(r["design_weight"]), 1 / (4 * p[n]))
                pair = [s for s in shots if int(s["path"]) == n and s["node"] == "16"]
                self.assertEqual(len(pair), 2)
                self.assertEqual(r["endpoint"] == "True", all(s["closed"] == "True" for s in pair))
            self.assertTrue(all(s["stereo_flips"] == "0" for s in shots))
            expected = [] if mode == "open" else [3]
            self.assertEqual([int(r["path"]) for r in winners if r["eligible"] == "True"], expected)
            self.assertFalse(read(folder / "decision.json")["supports_100x"])

    def test_restore_pdb_and_recompute(self):
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            for mode in MODES:
                shutil.copytree(RESULT / mode, root / mode)
                (root / mode / "initial.pdb").unlink()
            result = replay(root)
            self.assertEqual(result.returncode, 0, result.stderr)
            for mode in MODES:
                new = root / (mode + "-analysis")
                old = RESULT / (mode + "-analysis")
                d = read(new / "decision.json")
                c = read(new / "total.json")
                self.assertEqual(d, read(old / "decision.json"))
                self.assertEqual(c, read(old / "total.json"))
                saved = (root / mode / "initial.pdb").read_bytes()
                self.assertEqual(hashlib.sha256(saved).hexdigest(), c["sha256"])
                cost = sum(read(root / mode / "wall.json")["elapsed"].values())
                self.assertAlmostEqual(cost + d["audit_s"] + c["topology_s"], c["all_s"])
                for path in sorted(old.glob("*.csv")):
                    for u, v in zip(rows(path), rows(new / path.name), strict=True):
                        self.assertEqual(u.keys(), v.keys())
                        for k in u:
                            if u[k] != v[k]:
                                self.assertAlmostEqual(float(u[k]), float(v[k]), places=8)

    def test_tampered_topology_is_rejected(self):
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            (root / "open").mkdir()
            (root / "open/initial.pdb").write_text("invalid topology")
            result = replay(root)
            self.assertNotEqual(result.returncode, 0)
            self.assertIn("AssertionError", result.stderr)
            self.assertFalse((root / "open-analysis").exists())


if __name__ == "__main__":
    unittest.main()
