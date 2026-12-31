"""Paired equal-drift comparison with two constrained, symmetric force splittings."""

import csv
import json
import sys
from pathlib import Path
from time import perf_counter as now

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path[:0] = [str(ROOT / "v23"), str(ROOT / "v26")]
import pulse23 as p  # noqa: E402

A = (3 - np.sqrt(5.0)) / 2


def integrator(mm):
    it = mm.CustomIntegrator(0.001)
    it.setConstraintTolerance(1e-9)
    it.setKineticEnergyExpression("0.5*m*v*v")
    it.addPerDofVariable("tmp", 0)
    it.addGlobalVariable("a", A)
    it.addComputePerDof("v", "v+a*dt*f/m")
    it.addComputePerDof("x", "x+dt*v")
    it.addComputePerDof("tmp", "x")
    it.addConstrainPositions()
    it.addComputePerDof("v", "v+(x-tmp)/dt+(1-a)*dt*f/m")
    it.addConstrainVelocities()
    it.addComputeGlobal("a", "1-a")
    return it


def inputs():
    q = ROOT / "v26/results"
    records = json.loads((q / "pulse.json").read_text())
    with np.load(q / "corrected.npz") as z:
        for r, x in zip(records, z["minimized"], strict=True):
            yield "minimized", r["id"], x, r["dseed"], r["di"], r["u"]
    with np.load(p.DATA) as z:
        for i in range(0, 32, 4):
            x = z["inputs"][i]
            seed, di, u = p.draw(i, p.distances(x, z["ca"]))
            yield "md", i, x, seed, di, u


def run(out):
    start = now()
    import physical18 as md

    out.mkdir(exist_ok=False)
    mm = md.mm
    ca, ctx, it = p.setup(md)
    alt = integrator(mm)
    other = mm.Context(ctx.getSystem(), alt, md.PLAT, dict(md.PROPS, Threads="1"))
    arms = [(ctx, it), (other, alt)]
    rows = []
    profiles = []
    ends = []
    for j, (group, i, x, seed, di, u) in enumerate(inputs()):
        ctx.setPositions(x)
        ctx.applyConstraints(1e-9)
        ctx.setVelocitiesToTemperature(320.0, seed)
        ctx.applyVelocityConstraints(1e-9)
        x0, v0, e0, k0 = p.snap(ctx)
        params = p.schedule(1, di)
        for flag in (j % 2, 1 - j % 2):
            tic = now()
            c, h = arms[flag]
            c.setPositions(x0)
            c.setVelocities(v0)
            d = np.array([p.distances(x0, ca), *p.propagate(c, h, params, ca, True)])
            y, w, e1, k1 = p.snap(c)
            dh = (e1 - e0) + (k1 - k0)
            work = p.work(d, params)
            info = p.details(d, 1, di, dh, u)
            forward = now() - tic
            check = now()
            c.setVelocities(-w)
            p.propagate(c, h, params[::-1], ca, False)
            back = p.snap(c)[0]
            if not np.isfinite([dh, work]).all() or not np.isfinite(back).all():
                raise ValueError((i, flag))
            rows.append(
                dict(
                    group=group,
                    id=i,
                    alt=flag,
                    seed=seed,
                    di=di,
                    u=u,
                    e0=e0,
                    k0=k0,
                    e1=e1,
                    k1=k1,
                    dh=dh,
                    work=work,
                    error=dh - work,
                    **info,
                    inverse_nm=abs(x0 - back).max(),
                    forward_s=forward,
                    reverse_s=now() - check,
                )
            )
            profiles.append(d)
            ends.append(y)
        print(group, i, round(now() - start, 2), flush=True)
    np.savez_compressed(out / "moves.npz", profiles=profiles, ends=ends, ca=ca)
    with (out / "paths.csv").open("x") as f:
        writer = csv.DictWriter(f, rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    (out / "timing.json").write_text(
        json.dumps(
            dict(openmm=mm.__version__, numpy=np.__version__, total_s=now() - start), indent=2
        )
        + "\n"
    )


if __name__ == "__main__":
    run(Path(sys.argv[1]))
