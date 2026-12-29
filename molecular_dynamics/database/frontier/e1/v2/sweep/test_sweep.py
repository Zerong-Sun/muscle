"""Small offline tests for K02 design and audit invariants."""

import itertools
import json
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np
import report
import run
from bounds import node_bound

from archive import frame_reference, monitor_rows


class DesignTests(unittest.TestCase):
    def test_each_configuration_occurs_before_and_after_each_other_twice(self):
        for stage in ("tune", "confirm"):
            rows = run.schedule(stage, "q90")
            pairs = {(r["arm"], r["seed"]): r["slot"] for r in rows}
            arms = {r["arm"] for r in rows}
            self.assertEqual(len(arms), 19 if stage == "tune" else 2)
            self.assertEqual(len(pairs), len(rows))
            for a, b in itertools.combinations(arms, 2):
                self.assertEqual(sum(pairs[a, s] < pairs[b, s] for s in run.SCHEDULE[stage]), 2)

    def test_all_sixteen_distinct_plugins_or_compile_settings(self):
        envs = [run.settings(a, Path(".")) for a in run.ARMS if a.startswith("z")]
        self.assertEqual(len({frozenset(e.items()) for e in envs}), 16)
        self.assertEqual(sum("BCC_SINGLE_WORD" in e for e in envs), 8)
        self.assertNotIn("OPENMM_PLUGIN_DIR", run.settings("stock", Path(".")))

    def test_per_seed_2x2x2x2_effects(self):
        # Synthetic unit timings. Only a move to 32 bits doubles the time.
        profile = [
            dict(phase="tune", seed=s, arm=a, wall_s=2.0 if a.endswith("_p32") else 1.0)
            for s in run.SCHEDULE["tune"]
            for a in run.ARMS
        ]
        rows = report.effects(profile)
        self.assertEqual(len(rows), 16)
        for r in rows:
            self.assertEqual(r["n"], 8)
            self.assertEqual(r["median_pct"], 100.0 if r["factor"] == "bits" else 0)

    def test_speed_does_not_override_gate(self):
        acc = [dict(arm=a, pass_all=int(a != "stock")) for a in ("stock", "q90", "v16")]
        timings = [dict(arm=r["arm"], paired_pct=d) for r, d in zip(acc, (-10, 20, 0), strict=True)]
        with (
            patch.object(report, "screen", return_value=acc),
            patch.object(report, "wall", return_value=timings),
        ):
            self.assertEqual(report.select(Path(".")), "q90")

    def test_foreign_client_rejected(self):
        rows = [
            dict(phase="before", foreign=0, own=0),
            dict(phase="run", foreign=1, own=1),
            dict(phase="end", rc=0, overlap=False),
        ]
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / "guard.jsonl"
            path.write_text("".join(json.dumps(r) + "\n" for r in rows))
            with self.assertRaises(AssertionError):
                monitor_rows(path)

    def test_published_reference_and_integer_replay(self):
        labels, norms = frame_reference("accuracy")
        self.assertEqual(len(labels), 24)
        self.assertEqual(labels[:2], [(101, 0.5), (101, 2.5)])
        self.assertGreater(min(norms), 0)
        with np.load(run.BASE / "v16/held.npz") as h:
            self.assertEqual(node_bound(h["x"][0], 24), 129580413)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without Python optimization")
    unittest.main()
