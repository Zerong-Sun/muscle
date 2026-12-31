# ruff: noqa: E402
"""Lock before minimization, propagate complete paired pools, then score all domains."""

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
F = HERE.parents[1]
RAW = F / "internal/data"
V29 = HERE.parent / "v29/results"
DOMAINS = ("1e8rA00", "1ha8A00", "1kwgA03")
SEED = 2026123131
LOCKED = (
    "PROTOCOL.md",
    "run31.py",
    "worker31.py",
    "../v8/trial.py",
    "../../internal/system_md.py",
    "../v25/sources.sha256",
)


def read(p):
    return json.loads(p.read_text())


def save(p, x):
    with p.open("x") as f:
        json.dump(x, f, indent=2, allow_nan=False)
        f.write("\n")


def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def source(d):
    return F / "b2/v1/inputs" / (d + ".npz")


def task(d):
    return HERE.parent / "v25/results" / (d + ".json")


def designs():
    m = np.zeros((70, 8), np.uint8)
    np.put_along_axis(m, np.array(list(itertools.combinations(range(8), 4))), 1, axis=1)
    a = np.arange(8)
    split = np.array([a // 4, a // 2 % 2, a % 2]).T
    ok = m @ split == 2
    return dict(quota=m[ok.all(1)], direction=m[ok[:, 0]], uniform=m)


def seed(d, i, j, k):
    return (
        int(np.random.SeedSequence([SEED, DOMAINS.index(d), i, j, k]).generate_state(1)[0])
        % 2147483646
        + 1
    )


def plan(d):
    if not __debug__:
        raise ValueError("assertions required")
    files = {name: digest(HERE / name) for name in LOCKED}
    for line in (HERE / "protocol.sha256").read_text().splitlines():
        sha, name = line.split()
        assert sha == files[name]
    draws = {}
    for j, (mode, m) in enumerate(designs().items()):
        assert (m.mean(0) == 0.5).all()
        base = SEED + 10 * DOMAINS.index(d) + j
        draw = int(np.random.default_rng(base).integers(len(m)))
        draws[mode] = dict(
            seed=base,
            count=len(m),
            draw=draw,
            selected=np.flatnonzero(m[draw]).tolist(),
            probability=0.5,
        )
    pool = V29 / d
    meta = read(pool / "pool.json")
    assert meta["sha256"] == digest(pool / "pool.npz")
    with np.load(pool / "pool.npz") as z, np.load(source(d)) as f:
        a = np.arange(8)
        for k, v in dict(
            ids=a, target=np.where(a < 4, 1, -1), blend=a // 2 % 2, strength=a % 2, ca=f["ca"]
        ).items():
            np.testing.assert_array_equal(z[k], v)
        assert z["starts"].shape == (8, *f["x0"].shape) and np.isfinite(z["starts"]).all()
        assert z["valid"].shape == (8,) and z["valid"].dtype == np.bool_
        assert np.flatnonzero(z["valid"]).tolist() == meta["selected"]
    model = read(task(d))
    assert model["replicas"] == [0, 1]
    return dict(
        domain=d,
        draws=draws,
        files=files,
        valid=meta["selected"],
        pairs=model["pairs"],
        pool=meta["sha256"],
        metadata=digest(pool / "pool.json"),
        inputs={
            str(p.relative_to(F)): digest(p)
            for p in (source(d), task(d), RAW / (d + ".pdb"), RAW / (d + ".bonds"))
        },
    )


def run(out, phase, engine):
    d = out.name
    if phase == "prep":
        p = plan(d)
        out.mkdir(parents=True, exist_ok=False)
        save(out / "plan.json", p)
        t = now()
        subprocess.run([engine, "-B", str(HERE / "worker31.py"), phase, str(out)], check=True)
        save(out / "prep-clock.json", dict(freeze_s=t - START, prep_s=now() - t))
    elif phase == "md":
        assert read(out / "plan.json") == plan(d)
        clocks = {}
        for arm in ("direct", "deep") if DOMAINS.index(d) % 2 else ("deep", "direct"):
            t = now()
            subprocess.run([engine, "-B", str(HERE / "worker31.py"), arm, str(out)], check=True)
            clocks[arm] = now() - t
            print(d, arm, clocks[arm], flush=True)
        clocks["total_s"] = now() - START
        save(out / "md-clock.json", clocks)
    else:
        raise ValueError(phase)
    print(d, phase, now() - START, flush=True)


if __name__ == "__main__":
    run(Path(sys.argv[2]).resolve(), sys.argv[1], sys.argv[3])
