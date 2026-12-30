"""Enable one chiral-volume penalty only during V9's minimization stage."""

import argparse
import hashlib
import json
import os
import subprocess
import sys
from functools import wraps
from pathlib import Path
from time import perf_counter
from unittest.mock import patch

HERE = Path(__file__).resolve().parent
V9 = HERE.parent / "v9"
V7 = HERE.parent / "v7"
OUT9 = V9 / "results/2026-12-30/V9"
K = 5.0e9
LIMIT = 0.0015
EXPR = (
    "0.5*guardK*max(0,0.0015-hand*vol)^2;"
    "vol=(x1-x2)*((y3-y2)*(z4-z2)-(z3-z2)*(y4-y2))"
    "-(y1-y2)*((x3-x2)*(z4-z2)-(z3-z2)*(x4-x2))"
    "+(z1-z2)*((x3-x2)*(y4-y2)-(y3-y2)*(x4-x2))"
)


def centers(lines):
    import numpy as np

    pos = np.array([[float(row[j : j + 8]) for j in (30, 38, 46)] for row in lines])
    groups = {}
    for k, row in enumerate(lines):
        groups.setdefault(row[22:26], {})[row[12:16].strip()] = k
    out = []
    for g in groups.values():
        names = ("N", "CA", "C", "CB")
        if all(name in g for name in names):
            index = [g[name] for name in names]
            n, a, b, h = pos[index]
            hand = np.sign(np.linalg.det([n - a, b - a, h - a]))
            assert hand != 0
            out.append((index, float(hand)))
    return out


def gpu_run(out):
    sys.path.insert(0, str(V7))
    import gpu
    from openmm import app

    gpu.c.SEED = 409331
    sites = centers(gpu.c.lines)
    original = app.ForceField.createSystem
    relax = gpu.mm.LocalEnergyMinimizer.minimize
    timing = []

    @wraps(original)
    def guarded_system(*args, **kwargs):
        s = original(*args, **kwargs)
        start = perf_counter()
        force = gpu.mm.CustomCompoundBondForce(4, EXPR)
        force.addPerBondParameter("hand")
        force.addGlobalParameter("guardK", K)
        for idx, hand in sites:
            force.addBond(idx, [hand])
        s.addForce(force)
        timing.append(dict(setup=perf_counter() - start, sites=len(sites)))
        return s

    def guarded_minimize(ctx, *args, **kwargs):
        timing[-1]["active"] = ctx.getParameter("guardK")
        assert timing[-1]["active"] == K
        relax(ctx, *args, **kwargs)
        tick = perf_counter()
        ctx.setParameter("guardK", 0.0)
        timing[-1]["released"] = ctx.getParameter("guardK")
        assert timing[-1]["released"] == 0.0
        timing[-1]["disable"] = perf_counter() - tick

    with (
        patch.object(app.ForceField, "createSystem", guarded_system),
        patch.object(gpu.mm.LocalEnergyMinimizer, "minimize", guarded_minimize),
    ):
        gpu.run(out)
    gpu.c.dump(out / "guard.json", dict(expression=EXPR, sites=sites, ledger=timing))


def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def run(out):
    start = perf_counter()
    out.mkdir(exist_ok=False, parents=True)
    (out / "original").mkdir()
    sources = {
        k: digest(V9 / k)
        for k in (
            "../v12/PROTOCOL.md",
            "../v12/guard.py",
            "run.py",
            "local_frames.py",
            "../v7/common.py",
            "../v7/gpu.py",
            "../v7/generate.py",
            "../../internal/system_md.py",
        )
    }
    assert digest(HERE / "PROTOCOL.md") == (HERE / "protocol.sha256").read_text().split()[0]
    tick = perf_counter()
    subprocess.run(
        [sys.executable, "-B", str(V9 / "run.py"), str(out), "--stage", "build"], check=True
    )
    import numpy as np

    with np.load(out / "bridges.npz") as a, np.load(OUT9 / "bridges.npz") as b:
        for key in b.files:
            np.testing.assert_array_equal(a[key], b[key])
    gpu = perf_counter()
    subprocess.run([os.environ["P"], "-B", str(HERE / "guard.py"), str(out), "--gpu"], check=True)
    end = perf_counter()
    with (out / "wall.json").open("x") as f:
        json.dump(
            dict(
                times=dict(build=gpu - tick, gpu=end - gpu, total=end - start),
                sources=sources,
                md_hash=digest(out / "md.json"),
                guard_hash=digest(out / "guard.json"),
            ),
            f,
            indent=2,
        )


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("out", type=Path)
    cli.add_argument("--gpu", action="store_true")
    args = cli.parse_args()
    if args.gpu:
        gpu_run(args.out)
    else:
        run(args.out)
