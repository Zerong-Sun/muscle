"""Weak path proposals, then independent equal-seed launches from both arms."""

import json
import sys
from pathlib import Path
from time import perf_counter as clock

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "v23"), str(ROOT / "v18")]
import physical18 as md  # noqa: E402
import pulse23 as p  # noqa: E402


def seed(i, r, j):
    return int(np.random.SeedSequence([2026123126, i, r, j]).generate_state(1)[0]) % 2147483646 + 1


def correct(out):
    ids = json.loads((out / "allocation.json").read_text())["selected"]
    with np.load(out / "pool.npz") as z:
        pool = z["paths"][:, -1]
    ca, ctx, it = p.setup(md)
    starts = []
    baseline = []
    proposed = []
    records = []
    for i in ids:
        t = clock()
        y = md.relax(ctx, pool[i])
        ctx.setPositions(y)
        ctx.applyConstraints(1e-9)
        dseed = seed(i, 0, 3)
        ctx.setVelocitiesToTemperature(320.0, dseed)
        ctx.applyVelocityConstraints(1e-9)
        x, v, e0, k0 = p.snap(ctx)
        d0 = p.distances(x, ca)
        _, di, u = p.draw(2600 + i, d0)
        params = p.schedule(1, di)
        begin = clock()
        d = np.array([d0, *p.propagate(ctx, it, params, ca, True)])
        z, w, e1, k1 = p.snap(ctx)
        dh = e1 - e0 + k1 - k0
        if not np.isfinite(dh):
            raise ValueError("nonfinite proposal")
        info = p.details(d, 1, di, dh, u)
        ctx.setVelocities(-w)
        p.propagate(ctx, it, params[::-1], ca, False)
        back = p.snap(ctx)[0]
        error = float(abs(x - back).max())
        take = bool(info["accepted"] and error < 1e-4)
        records.append(
            dict(
                id=i,
                **info,
                back_nm=error,
                di=di,
                u=u,
                dseed=dseed,
                kept=take,
                dH=dh,
                profile=d.tolist(),
                min_s=begin - t,
                pulse_s=clock() - begin,
            )
        )
        starts.append(z if take else x)
        baseline.append(x)
        proposed.append(z)
    (out / "pulse.json").write_text(json.dumps(records, indent=2, allow_nan=False) + "\n")
    np.savez_compressed(
        out / "corrected.npz", ids=ids, starts=starts, minimized=baseline, proposed=proposed
    )


if __name__ == "__main__":
    out = Path(sys.argv[1])
    md.seed = seed
    if sys.argv[2] == "deep":
        correct(out)
    md.launch(out, sys.argv[2])
