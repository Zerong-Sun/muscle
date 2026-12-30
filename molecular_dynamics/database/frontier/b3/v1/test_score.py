"""Exercise success and censoring paths separately from empirical accuracy."""

import unittest

import numpy as np
from evaluate import evaluate


def fixture(label="positive", share=False, fail=False):
    # Mock the endpoint matcher to isolate bookkeeping and ancestry.
    def judge(case, frames):
        return label, np.ones(len(frames), bool), np.zeros(len(frames))

    stages = [
        dict(case="mock", arm="frontier", seed=17, steps=1280 * i, cpu_s=i / 10, wall_s=i / 9)
        for i in (1, 2)
    ]
    xyz = np.random.default_rng(46).normal(size=(16, 5, 24, 3))
    xyz[8, -3:] = xyz[0, -1] + np.random.default_rng(9).normal(size=(3, 24, 3)) * 0.002
    nodes = [dict(id=k, source="A", parent=-1, root=k, gate="near_A") for k in range(16)]
    for i in (0, 4, 5, 8):
        nodes[i]["gate"] = "pass"
    for i in (4, 5):
        nodes[i].update(source="challenge", parent=0, root=0)
    if share:
        nodes[8].update(parent=0, root=0)
    if fail:
        nodes[5]["gate"] = "drift"
    return evaluate("mock", stages, (xyz[0, 0], xyz, nodes, [], [], []), judge)


class Confirmation(unittest.TestCase):
    def test_confirm_when_other_root_arrives(self):
        r, _, curve = fixture()
        self.assertEqual((r["first_round"], r["first_steps"], r["censored"]), (2, 2560, 0))
        self.assertEqual([r["confirmed"] for r in curve[:2]], [0, 1])
        self.assertEqual([r["confirmed"] for r in curve[2:5]], [0, 0, 1])

    def test_shared_parent_or_failed_replicate(self):
        for args in ({"share": True}, {"fail": True}):
            r, _, _ = fixture(**args)
            self.assertEqual((r["confirmed"], r["censored"], r["first_cpu_s"]), (0, 1, None))

    def test_control_is_not_a_target(self):
        r, _, _ = fixture("control")
        self.assertEqual((r["confirmed"], r["alert"], r["censored"]), (None, 1, None))


if __name__ == "__main__":
    unittest.main()
