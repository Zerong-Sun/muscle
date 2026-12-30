"""Local handoff tests. No public tasks, endpoints, or scoring keys are needed."""

import csv
import json
import tempfile
import unittest
from pathlib import Path

import numpy as np
import transfer

FIELDS = ["wall_s", "cpu_core_s", "gpu_device_s", "storage_bytes", "failures", "amount", "currency"]


def fixture():
    # Match the B3 development input. The second discovery has a deliberate gap.
    with np.load(transfer.HERE.parents[2] / "internal/results/conformations.npz") as data:
        a = data["1e8rA00_initial"]
    gap = a.copy()
    gap[10] += 1
    return dict(
        cost_fields=FIELDS,
        cases=[
            dict(id="D1", task="discovery", target="dev", a_nm=a.tolist()),
            dict(id="D2", task="discovery", target="dev", a_nm=gap.tolist()),
            dict(id="P", task="path", target="dev"),
        ],
    )


class TransferTests(unittest.TestCase):
    def test_local_release(self):
        with tempfile.TemporaryDirectory() as temp:
            split = Path(temp) / "public/split.json"
            split.parent.mkdir()
            split.write_text(json.dumps(fixture()))
            out = Path(temp) / "result"
            transfer.generate(split, out)
            transfer.check(split, out)
            with (out / "tasks.csv").open() as f:
                statuses = [r["status"] for r in csv.DictReader(f)]
            self.assertEqual(statuses[0], "searched")
            self.assertTrue(statuses[1].startswith("input_rejected"))
            self.assertEqual(statuses[2], "path_abstain")
            for frozen in (out / "frozen").glob("*.json"):
                self.assertTrue(
                    all(
                        row["prediction_nm"] is None
                        for row in json.loads(frozen.read_bytes())["predictions"][1:]
                    )
                )
            transfer.replay(split, out)
            with self.assertRaises(FileExistsError):
                transfer.generate(split, out)
            (out / "decisions.csv").write_bytes(b"tampered\n")
            with self.assertRaisesRegex(ValueError, "Changed archive"):
                transfer.check(split, out)

    def test_choice(self):
        # Test the decision rule only. No synthetic nodes enter a real receipt.
        a = np.asarray(fixture()["cases"][0]["a_nm"])
        frames = np.broadcast_to(a, (8, 5, *a.shape)).copy()
        nodes = [dict(id=i, root=i, source="A", gate="near_A", parent=-1) for i in range(8)]
        nodes[0]["gate"] = "pass"
        for i in (4, 5):
            nodes[i].update(source="challenge", root=0, parent=0, gate="pass")

        def decision():
            return transfer.recover("mock", (a, frames, nodes), {}, [])[1]

        self.assertIsNone(decision())
        nodes[1].update(root=0, gate="pass")
        self.assertIsNone(decision())
        nodes[1]["root"] = 1
        self.assertEqual(decision(), dict(ready=1, nodes=[0, 4, 5, 1]))
        nodes[5]["gate"] = "drift"
        self.assertIsNone(decision())


if __name__ == "__main__":
    unittest.main()
