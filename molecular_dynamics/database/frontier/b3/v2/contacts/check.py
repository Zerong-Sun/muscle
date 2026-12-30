"""Reproduce contact evidence and test edge cases without modifying the archive."""

from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from explore import RESULT, A, adjudicate, changes, digest, explore, require
from holdout import long_reference, window_sets


def test_rules():
    require(not changes(A).any(), "start counted as changed")
    frames = np.ones((5, 3), dtype=bool)
    frames[0, 1] = False
    np.testing.assert_array_equal(window_sets(frames).all(axis=1), [False, True])
    frames[2, 0] = False
    require(not window_sets(frames).all(axis=1).any(), "intermittent threshold")

    def seg(sid, root, parent=-1):
        return dict(
            segment=sid,
            root=root,
            parent=parent,
            round=sid // 6 + 1,
            kind="verify" if parent >= 0 else "explore",
            valid=1,
            velocity_seed=100 + sid,
            contacts="a|b|c",
        )

    rows = [seg(0, 0), seg(4, 0, 0), seg(5, 0, 0), seg(6, 0)]

    def current():
        return adjudicate("test", rows)[0]

    require(not current()["repeat"] and current()["both"], "shared lineage")
    rows[3]["root"] = 6
    require(current()["passed"] and current()["first_steps"] == 6000, "independent arrival")
    rows[2]["contacts"] = "a|b|d"
    require(current()["tested"] and not current()["passed"], "different third contact")
    del rows[1:3]
    require(current()["repeat"] and not current()["tested"], "no rechecks")


def hashes(folder):
    return {str(p.relative_to(folder)): digest(p) for p in folder.rglob("*") if p.is_file()}


if __name__ == "__main__":
    test_rules()
    with TemporaryDirectory() as tmp:
        out = Path(tmp) / "rerun"
        explore(out)
        long_reference(out)
        require(hashes(out) == hashes(RESULT), "different recomputed evidence")
    print("Contact windows, roots, verification, reference and complete archive match.")
