"""Rebuild initial velocities and recompute endpoint energies on CPU, zero time steps."""

import argparse
import json
from pathlib import Path
from time import perf_counter

import field30 as f
import numpy as np
import run30


def verify(domain, base):
    path = base / "results" / domain
    source = f.ROOT / "v31/results" / domain
    meta = json.loads((path / "ledger.json").read_text())
    _, ca, pairs = f.geometry(domain)
    ctx, it, digest, extra, version = run30.setup(domain, ca, pairs)
    assert digest == meta["system_sha256"] and version == meta["openmm"] == "8.6.1"
    assert f.sha(source / "minimized.npz") == meta["inputs"]
    assert int(ctx.getPlatform().getPropertyValue(ctx, "Threads")) == 1
    rows = np.genfromtxt(path / "shots.csv", delimiter=",", names=True)
    with np.load(path / "states.npz") as data:
        z = dict(data)
    for k, v in extra.items():
        np.testing.assert_allclose(z[k], v, atol=1.0e-12, rtol=1.0e-12)
    with np.load(source / "minimized.npz") as data:
        x0 = data["starts"]
    err = dict(coordinates=0.0, velocities=0.0, potential=0.0, kinetic=0.0)

    def compare(k, x, y, limit):
        gap = float(np.max(abs(x - y)))
        if not np.isfinite(gap) or gap > limit:
            raise ValueError((domain, k, gap))
        err[k] = max(gap, err[k])

    for j, x in enumerate(x0):
        ctx.setPositions(x)
        ctx.applyConstraints(1.0e-9)
        ctx.setVelocitiesToTemperature(320.0, int(rows[2 * j]["seed"]))
        ctx.applyVelocityConstraints(1.0e-9)
        a, v, p, k = run30.snap(ctx)
        compare("coordinates", a, z["starts"][j], 1.0e-11)
        compare("velocities", v, z["v0"][j], 1.0e-10)
        for h in (2 * j, 2 * j + 1):
            compare("potential", p, rows[h]["e0"], 1.0e-5)
            compare("kinetic", k, rows[h]["k0"], 1.0e-8)
    for row, y, v in zip(rows, z["ends"], z["v1"], strict=True):
        ctx.setPositions(y)
        ctx.setVelocities(v)
        _, _, p, k = run30.snap(ctx)
        compare("potential", p, row["e1"], 1.0e-5)
        compare("kinetic", k, row["k1"], 1.0e-8)
    return dict(initial=len(x0), endpoints=len(rows), system=digest, max_abs=err)


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("version", type=int, choices=[30, 36])
    cli.add_argument("--out", type=Path)
    args = cli.parse_args()
    source = f.ROOT / f"v{args.version}"
    start = perf_counter()
    reports = {d: verify(d, source) for d in f.DOMAINS}
    info = dict(version=args.version, elapsed_s=perf_counter() - start, domains=reports)
    if args.out:
        args.out.parent.mkdir(exist_ok=True, parents=True)
        with args.out.open("x") as fp:
            json.dump(info, fp, indent=2, allow_nan=False)
            fp.write("\n")
    print(reports)
