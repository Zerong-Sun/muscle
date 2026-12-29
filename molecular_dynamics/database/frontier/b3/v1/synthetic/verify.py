"""Offline integrity, oracle, holdout and exact replay checks; no original file edits."""

import math
import shutil
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from field import CASES, A, oracle, roots
from judge import check, judge, match, read
from run import SEEDS, digest, run
from search import ARMS, COST, ROUNDS, search


def tests():
    for case in CASES:
        f = oracle(case)
        centers = roots(case)
        for z in (A, *centers):
            assert abs(f(z)) < 1e-12
            assert f(z + 0.001).real < 0

        def potential(z, centers=centers):
            p = z * math.prod(1 - z / r for r in centers)
            return 15 * math.log1p(abs(p) ** 2)

        point = -0.8 + 0.33j
        for d in (1e-6, 1e-6j):
            difference = potential(point + d) - potential(point - d)
            assert abs(difference + 2 * (f(point) * d.conjugate()).real) < 1e-12
        paths = np.zeros((3, 8), complex)
        assert not match(A, paths, centers)
        for label, z in enumerate(centers, 1):
            paths[:] = z
            assert match(z, paths, centers) == label
            paths[1, -1] = A  # return to A in either independent check must veto
            assert not match(z, paths, centers)
    for arm in ARMS:
        seen = []

        def independent(z, seen=seen):
            seen.append(z)
            return -z

        g = list(search(arm, A, independent, 5))
        assert len(seen) == ROUNDS * COST
        for i, (row, paths) in enumerate(g):
            assert row["parent"] < i
            if row["parent"] >= 0:
                ancestor = g[row["parent"]][1][0, row["frame"]]
                assert complex(row["start_x"], row["start_y"]) == ancestor
            assert seen[i * COST + COST // 3] == seen[i * COST + COST * 2 // 3] == paths[0, -1]


def verify(out, full=False):
    tests()
    check(out)
    ledger = read(out / "costs.csv")
    assert len(ledger) == len(CASES) * SEEDS * len(ARMS)
    assert all(int(r["forces"]) == COST * ROUNDS for r in ledger)
    with TemporaryDirectory() as tmp:
        scratch = Path(tmp)
        judge(out, scratch / "scores")
        for path in (scratch / "scores").glob("*.csv"):
            assert digest(path) == digest(out / "scores" / path.name), path
        if full:
            rerun = scratch / "rerun"
            run(rerun)
            for name in ("predictions.csv", "paths.npz"):
                assert digest(rerun / name) == digest(out / name), name
        bad = scratch / "bad"
        bad.mkdir()
        shutil.copyfile(out / "freeze.json", bad / "freeze.json")
        (bad / "predictions.csv").write_bytes(b"wrong")
        try:
            check(bad)
        except ValueError as error:
            assert "Frozen file changed" in str(error)
        else:
            raise AssertionError("altered prediction went undetected")
    print(f"OK: {len(ledger)} runs, {len(ledger) * COST * ROUNDS} forces, full replay={full}")


if __name__ == "__main__":
    verify(Path(sys.argv[1]), "--full" in sys.argv)
