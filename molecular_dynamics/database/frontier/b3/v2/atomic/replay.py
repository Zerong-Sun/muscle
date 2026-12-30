"""Regenerate production in scratch and compare every numeric array and decision."""

import os
import subprocess
import sys
import tempfile
import time
from pathlib import Path

import numpy as np
from evidence import read
from search_atomic import save_csv, sha

HERE = Path(__file__).resolve().parent
D = HERE / "results/2026-12-29"


def main(dest):
    if dest.exists():
        raise FileExistsError(dest)
    rows = []
    with tempfile.TemporaryDirectory() as td:
        tmp = Path(td) / "rerun"
        env = dict(os.environ, PYTHON=sys.executable)
        t = time.monotonic()
        subprocess.run(["sh", str(HERE / "run.sh"), str(tmp), "5"], env=env, check=True)
        elapsed = time.monotonic() - t
        src = D / "production"
        for r in read(tmp / "costs.csv"):
            if r["round"] != "3":
                continue
            name = r["trial"]
            a = tmp / name
            b = src / name
            with np.load(a / "trace.npz") as f, np.load(b / "trace.npz") as g:
                assert set(f.files) == set(g.files)
                for k in f.files:
                    np.testing.assert_array_equal(f[k], g[k])
            assert {p.name for p in a.iterdir()} == {p.name for p in b.iterdir()}
            for p in a.glob("*.csv"):
                if p.name != "rounds.csv":
                    assert sha(p) == sha(b / p.name), p
            rows.append(
                dict(
                    trial=name,
                    arrays_identical=True,
                    decisions_identical=True,
                    cpu_s=r["cpu_s"],
                    wall_s=r["wall_s"],
                    batch_elapsed_s=elapsed,
                )
            )
        assert len(rows) == 20
    save_csv(dest, rows)
    print(len(rows), "trials identical")


if __name__ == "__main__":
    main(Path(sys.argv[1]))
