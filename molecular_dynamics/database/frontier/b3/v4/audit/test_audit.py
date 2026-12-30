"""No MD. Mutations affect memory only, on one previously opened development task."""

import unittest

import audit
import numpy as np


class AuditTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.batch = audit.batches("development", ["domains-reach"])[0]
        cls.rows = [
            r for r in audit.read(cls.batch / "rounds.csv") if r["run"] == "h02_31903_hybrid"
        ]
        a, cls.x, cls.n, _, cls.chosen, _ = audit.decode(
            cls.batch, audit.stage.PANELS["domains"] / "public", cls.rows
        )
        cls.g = audit.Geometry(a)
        cls.vectors = audit.tail_checks(cls.g, cls.x, cls.n)

    def test_every_gate_matches_full_pairs(self):
        for i, node in enumerate(self.n):
            center = node["parent"] if node["source"] == "challenge" else i
            self.assertEqual(node["gate"], self.g.gate(self.x[i, -3:], self.x[center, -1]))

    def test_tampered_contact_is_rejected(self):
        fake = [dict(q) for q in self.n]
        fake[0]["contacts"] += 1
        with self.assertRaises(AssertionError):
            audit.tail_checks(self.g, self.x, fake)

    def test_swapped_launches_are_rejected(self):
        with self.assertRaises(AssertionError):
            audit.check_schedule(self.batch, self.rows, self.n, self.vectors, self.chosen[::-1])

    def test_only_separate_exploration_root_qualifies(self):
        x = np.repeat(self.x[0:1, -1:], 5, axis=0)
        nodes = [dict(gate="pass", root=i) for i in range(5)]
        self.assertTrue(audit.witness(0, 1, nodes, x))
        self.assertFalse(audit.witness(0, 4, nodes, x))
        nodes[1]["root"] = 0
        self.assertFalse(audit.witness(0, 1, nodes, x))

    def test_development_rejects_unknown_batch_without_opening(self):
        with self.assertRaises(AssertionError):
            audit.batches("development", ["unknown-special"])

    def test_selection_padding(self):
        pool = np.zeros((64, 20, 3))
        flags = np.zeros((64, 4))
        flags[4, :2] = 1
        self.assertEqual(audit.selected(pool, flags), [4] + [-1] * 7)


if __name__ == "__main__":
    unittest.main()
