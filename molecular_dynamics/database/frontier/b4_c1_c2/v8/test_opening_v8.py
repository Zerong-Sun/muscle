"""V8 CPU-only verification, no OpenMM and no file changes."""

import sys
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np


def modules():
    with patch.dict(sys.modules), patch.object(sys, "path", sys.path.copy()):
        for name in ("coupling", "evaluate", "trial"):
            sys.modules.pop(name, None)
        sys.path.insert(0, str(Path(__file__).resolve().parent))
        import coupling

        return coupling, coupling.ev, coupling.t


aux, ev, t = modules()


class OpeningTests(unittest.TestCase):
    def test_thresholds_and_unobserved_entries(self):
        x = np.array([[0.75, 0.75, 0.76], [0.77, 0.71, 0.7], [0.9, 0.83, 0.89], [0.85, 0.81, 0.91]])
        np.testing.assert_array_equal(ev.classify(x), [-1, 0, 1, 0])
        with self.assertRaises(ValueError):
            ev.classify(np.full((1, 3), np.nan))
        r, spans = ev.events(np.array([-1, -1, 1, 0, -1, -1, 1, 1, 0, 1, 1, 0, -1, -1]), 0.1, "toy")
        self.assertTrue(spans[0]["left_edge"] and spans[-1]["right_edge"])
        self.assertAlmostEqual(spans[0]["span_ps"], 0.1)
        self.assertEqual((r["c_to_o"], r["o_to_c"], r["roundtrip"]), (1, 1, True))
        self.assertFalse(r["any3"])
        for x in (np.array([-1, -1]), np.array([1, 1, 1])):
            q, _ = ev.events(x, 0.1, "separate")
            self.assertEqual(q["c_to_o"] + q["o_to_c"], 0)

    def test_independent_streams(self):
        keys = [t.seed(b, arm, j, r, k) for b, arm in t.ORDER for j, r, k in np.ndindex(4, 2, 2)]
        keys.extend(t.seed(b, "generate", 0, 2, k) for b, k in np.ndindex(4, 2))
        self.assertEqual(len(keys), len(set(keys)))

    def test_non_target_contrast(self):
        x = np.load(t.A)
        anchored = x["x0"][x["ca"]]
        _, contacts = aux.components(anchored)
        y = anchored.copy()
        y[t.PAIRS.ravel()] += 2
        _, changed = aux.components(y)
        self.assertEqual(len(contacts), 1185)
        np.testing.assert_array_equal(contacts, changed)
        data = t.read(t.HERE / "coupling.json")
        for name, value in aux.diagnose().items():
            if isinstance(value, dict):
                for key, stat in value.items():
                    np.testing.assert_allclose(stat, data[name][key], atol=1e-10)
            else:
                np.testing.assert_allclose(value, data[name], atol=1e-10)

    def test_no_ca_stereo_inversion_or_severe_heavy_atom_overlap(self):
        d = t.INTERNAL / "data"
        pdb = [
            s
            for s in (d / "1gcyA02.pdb").read_text().splitlines()
            if s.startswith(("ATOM", "HETATM"))
        ]
        atoms = {(r[22:26], r[12:16].strip()): j for j, r in enumerate(pdb)}
        ref = np.load(t.A)
        residues = [pdb[k][22:26] for k in ref["ca"] if pdb[k][17:21].strip() != "GLY"]
        indices = np.array([[atoms[r, a] for a in ("CA", "N", "C", "CB")] for r in residues])

        def signs(x):
            group = x[indices]
            return np.sign(np.linalg.det(group[:, 1:] - group[:, :1]))

        original = signs(ref["x0"])
        self.assertTrue(np.all(original != 0))
        adjacency = [set() for _ in pdb]
        for i, j in np.loadtxt(d / "1gcyA02.bonds", int):
            adjacency[i].add(j)
            adjacency[j].add(i)
        heavy = [j for j, line in enumerate(pdb) if line[76:78].strip() != "H"]
        pairs = []
        for i in heavy:
            close = adjacency[i].union(*(adjacency[j] for j in adjacency[i]))
            pairs.extend((i, j) for j in heavy if j > i and j not in close)
        i, j = np.array(pairs).T
        for b, arm in t.ORDER:
            with np.load(t.OUT / f"{arm}-{b}.npz") as z:
                for model in np.vstack((z["candidates"], z["ends"].reshape(-1, 797, 3))):
                    np.testing.assert_array_equal(signs(model), original)
                    self.assertGreater(np.linalg.norm(model[i] - model[j], axis=-1).min(), 0.15)

    def test_replay_and_forgery(self):
        result = ev.check()
        self.assertEqual(result["reference"]["roundtrip"], 3)
        self.assertEqual(result["generate"]["slots_any3"], 7)
        for arm in ev.ARMS:
            self.assertEqual(result[arm]["slots_final3"], 0)
            self.assertEqual(result[arm]["roundtrip"], 0)
        wall = ev.verify_records(t.OUT)
        wall["ledger"][0]["sha"] = "invalid"
        x = np.load(t.A)
        with self.assertRaises(AssertionError):
            ev.load_arm(t.OUT, wall, "direct", x["ca"], x["x0"])


if __name__ == "__main__":
    unittest.main()
