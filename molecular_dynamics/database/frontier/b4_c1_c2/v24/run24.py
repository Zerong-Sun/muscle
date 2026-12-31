# ruff: noqa: E402
"""Freeze a finite-population design, then launch isolated MD and scoring workers."""

from time import perf_counter as now

START = now()
import hashlib
import itertools
import json
import subprocess
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
POOL = HERE.parent / "v22/results"
SEED = 2026123124
JOBS = ("chosen-deep", "chosen-direct", "extra-direct", "extra-deep")
LOCKED = (
    "PROTOCOL.md",
    "run24.py",
    "worker24.py",
    "../v18/study18.py",
    "../v18/physical18.py",
    "../v18/backbone18.py",
    "../v15/kernel15.py",
    "../v15/run15.py",
    "../v11/report.py",
    "../v11/collective.py",
    "../v8/trial.py",
)


def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def read(p):
    return json.loads(p.read_text())


def save(path, data):
    with path.open("x") as f:
        json.dump(data, f, indent=2, allow_nan=False)
        f.write("\n")


def designs():
    full = np.asarray(list(itertools.combinations(range(16), 8)))
    mask = np.zeros((len(full), 16), dtype=np.uint8)
    np.put_along_axis(mask, full, 1, axis=1)
    grid = mask.reshape(-1, 4, 4)
    rows = (grid.sum(2) == 2).all(1)
    cols = (grid.sum(1) == 2).all(1)
    return dict(balanced=mask[rows & cols], source=mask[rows], uniform=mask)


def seed(i, r, kind):
    x = int(np.random.SeedSequence([SEED, i, r, kind]).generate_state(1)[0])
    return 1 + x % 2147483646


def plan():
    if not __debug__:
        raise ValueError("assertions required")
    files = {k: digest(HERE / k) for k in LOCKED}
    for line in (HERE / "protocol.sha256").read_text().splitlines():
        sha, name = line.split()
        assert files[name] == sha
    assert len({seed(i, j, k) for i, j, k in np.ndindex(16, 3, 2)}) == 96
    draws = {}
    for j, (name, m) in enumerate(designs().items()):
        assert len(m) == [90, 1296, 12870][j] and (m.mean(0) == 0.5).all()
        draw = int(np.random.default_rng(SEED + j).integers(len(m)))
        draws[name] = dict(
            seed=SEED + j,
            configurations=len(m),
            draw=draw,
            selected=np.flatnonzero(m[draw]).tolist(),
            p=0.5,
        )
    meta = read(POOL / "pool.json")
    assert meta["sha256"] == digest(POOL / "pool.npz")
    with np.load(POOL / "pool.npz") as z:
        ids = np.arange(16)
        np.testing.assert_array_equal(z["ids"], ids)
        np.testing.assert_array_equal(z["source"], ids // 4)
        np.testing.assert_array_equal(z["strength"], ids % 4)
        assert z["starts"].shape == (16, 797, 3) and np.isfinite(z["starts"]).all()
        assert z["valid"].shape == (16,) and z["valid"].dtype == np.bool_
        assert np.flatnonzero(z["valid"]).tolist() == meta["selected"]
    return dict(
        files=files,
        draws=draws,
        pool=digest(POOL / "pool.npz"),
        metadata=digest(POOL / "pool.json"),
        valid=meta["selected"],
        jobs=list(JOBS),
    )


def score(root):
    sys.path.insert(0, str(HERE.parent / "v18"))
    import study18

    arm = root.name.split("-")[-1]
    if (
        digest(HERE.parents[1] / "internal/data/1gcyA02.npz")
        != "d927904a45d288f891ae2ea9b261f236c200df299ef0700c0f958fe71a74d126"
    ):
        raise ValueError("unexpected reference")
    table, summary = study18.score(root, arm)
    save(root / "score.json", dict(rows=table, summary=summary))


def launch(out, engine):
    out.mkdir(exist_ok=False, parents=True)
    save(out / "plan.json", plan())
    times = dict(freeze=now() - START)
    for task in ("md", "score"):
        for name in JOBS:
            begin = now()
            if task == "md":
                cmd = [engine, "-B", str(HERE / "worker24.py"), str(out / name), sys.executable]
            else:
                cmd = [sys.executable, "-B", str(HERE / "run24.py"), "score", str(out / name)]
            subprocess.run(cmd, check=True)
            times[task + "_" + name] = now() - begin
            print(task, name, times[task + "_" + name], flush=True)
    times["total_s"] = now() - START
    save(out / "measured.json", times)


if __name__ == "__main__":
    if sys.argv[1] == "gate":
        sys.path.insert(0, str(HERE.parent / "v18"))
        from backbone18 import Chain

        print(
            json.dumps(
                Chain().check(np.frombuffer(sys.stdin.buffer.read(), np.float64).reshape(797, 3)),
                allow_nan=False,
            )
        )
    elif sys.argv[1] == "run":
        launch(Path(sys.argv[2]).resolve(), sys.argv[3])
    elif sys.argv[1] == "score":
        score(Path(sys.argv[2]).resolve())
    else:
        raise ValueError(sys.argv[1])
