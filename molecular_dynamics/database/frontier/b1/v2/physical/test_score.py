import unittest

import numpy as np
from score import classify, water_count


class TestScore(unittest.TestCase):
    def test_periodic_and_distinct(self):
        heavy = np.array([[0.1, 0.0, 0.0], [0.05, 0.0, 0.0]])
        w = np.array([[1.99, 0.0, 0.0], [0.2, 0.0, 0.0], [0.8, 0.0, 0.0]])
        self.assertEqual(water_count(heavy, w, np.eye(3) * 2), 2)

    def test_terminal_return(self):
        cfg = dict(core=0.6, buffer=0.1)
        for side in [0, 1]:
            r = classify((2 * side - 1) * np.array([0.8, 0.1, 0.6]), side, [-100, 0, 50], cfg)
            self.assertEqual(r["first_loss_step"], 0)
            self.assertTrue(r["terminal_core"])
            self.assertFalse(r["uninterrupted"])
            self.assertFalse(r["right_censored"])

    def test_preparation_loss(self):
        r = classify(np.array([-0.2, 0.9]), 1, [-100, 0], dict(core=0.6, buffer=0.1))
        self.assertEqual(r["first_loss_step"], -100)
        self.assertTrue(r["terminal_side"])
        self.assertFalse(r["uninterrupted"])


if __name__ == "__main__":
    unittest.main()
