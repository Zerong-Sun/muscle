"""Test a palindromic sequence of backbone moves and constrained HMC transitions."""

import csv
import json
import sys
from pathlib import Path
from time import perf_counter as now

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "v20"))
import torsion20 as m  # noqa: E402

ROOT = 2026123121
N = 24
STEPS = 4


def integrator(mm):
    it = mm.CustomIntegrator(0.0015)
    it.setConstraintTolerance(1e-9)
    it.setKineticEnergyExpression("0.5*m*v*v")
    it.addPerDofVariable("trial", 0)
    it.addComputePerDof("v", "v+0.5*dt*max(-1500,min(1500,f))/m")
    it.addComputePerDof("x", "x+dt*v")
    it.addComputePerDof("trial", "x")
    it.addConstrainPositions()
    it.addComputePerDof("v", "v+(x-trial)/dt+0.5*dt*max(-1500,min(1500,f))/m")
    it.addConstrainVelocities()
    return it


def choose(x, ca, anchors, t):
    rng = np.random.default_rng([ROOT, t])
    q = m.prev.proposal(x, ca, anchors)
    k, d = divmod(int(rng.choice(q.size, p=q.ravel())), 2)
    return k, d, q[k, d], rng.random(), rng


def decision(work, q, r, u):
    a = m.prev.ratio(0.0, work, q, r)
    return float(a), int(np.log(u) < a)


def velocity_seed(t, j):
    return 1 + int(np.random.SeedSequence([ROOT, t, j, 88]).generate_state(1)[0]) % 2147483646


def dump(path, rows):
    with path.open("x") as f:
        w = csv.DictWriter(f, rows[0], lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def run(out):
    begin = now()
    import physical18 as md

    mm = md.mm
    out.mkdir(exist_ok=False)
    ca, xs, anchors, theta, axes, bonds, depth, before = m.source()
    raw = md.prep()[-1]
    it = integrator(mm)
    props = dict(md.PROPS, Threads="1")
    ctx = mm.Context(raw, it, md.PLAT, props)

    def energy(x):
        ctx.setPositions(x)
        return ctx.getState(energy=True).getPotentialEnergy()._value

    def snapshot():
        s = ctx.getState(energy=True, positions=True, velocities=True)
        return (
            s.getPositions(asNumpy=True)._value,
            s.getVelocities(asNumpy=True)._value,
            s.getPotentialEnergy()._value,
            s.getKineticEnergy()._value,
        )

    def rev(x, k, d):
        return m.prev.proposal(x, ca, anchors)[k, 1 - d]

    records = []
    segments = []
    ends = []
    choices = []
    starts = []
    checks = []
    setup = now()
    for t, x0 in enumerate(xs[:32]):
        start = now()
        x = x0.copy()
        ctx.setPositions(x)
        ctx.applyConstraints(1e-9)
        x = ctx.getState(positions=True).getPositions(asNumpy=True)._value
        starts.append(x)
        # The constrained projection is applied to both paired inputs, before calculating q.
        k, d, q, u, rng = choose(x, ca, anchors, t)
        v = theta[k] * (1 - 2 * d)
        ep = energy(x)
        init = ep
        whole = m.turn(x, axes, depth, v)
        jump = energy(whole) - init
        r0 = rev(whole, k, d)
        a0, ok0 = decision(jump, q, r0, u)
        w = 0.0
        half = v / (2 * N)
        tic = now()
        for j in range(N):
            y = m.turn(x, axes, depth, half)
            ctx.setPositions(y)
            seed = velocity_seed(t, j)
            ctx.setVelocitiesToTemperature(320.0, seed)
            ctx.applyVelocityConstraints(1e-9)
            y0, v0, p0, k0 = snapshot()
            it.step(STEPS)
            y1, v1, p1, k1 = snapshot()
            if not np.isfinite([p0, p1, k0, k1]).all():
                raise ArithmeticError((t, j))
            if j == 0:
                ctx.setVelocities(-v1)
                it.step(STEPS)
                xback, vback, _, _ = snapshot()
                checks.append(
                    dict(
                        frame=t,
                        max_nm=float(abs(y0 - xback).max()),
                        max_velocity_nm_ps=float(abs(v0 + vback).max()),
                    )
                )
            delta_h = (p1 - p0) + (k1 - k0)
            u1 = rng.random()
            take = bool(np.log(u1) < min(0.0, -delta_h / m.prev.RT))
            x = m.turn(y1 if take else y0, axes, depth, half)
            end = energy(x)
            left = p0 - ep
            right = end - (p1 if take else p0)
            w += left + right
            segments.append(
                dict(
                    frame=t,
                    step=j,
                    seed=seed,
                    previous=ep,
                    p0=p0,
                    k0=k0,
                    p1=p1,
                    k1=k1,
                    delta_h=delta_h,
                    u=u1,
                    accept=int(take),
                    after=end,
                    work=left + right,
                )
            )
            ep = end
        r = rev(x, k, d)
        a, ok = decision(w, q, r, u)
        s = m.prev.state(starts[-1], ca)
        end0 = m.prev.state(whole, ca)
        end = m.prev.state(x, ca)
        records.append(
            dict(
                frame=t,
                arm="direct" if t < 16 else "deep",
                channel=k,
                sign=1 - 2 * d,
                forward=q,
                u=u,
                source=s,
                whole_target=end0,
                whole_reverse=r0,
                whole_work=jump,
                whole_log_accept=a0,
                whole_accept=ok0,
                target=end,
                reverse=r,
                work=w,
                log_accept=a,
                accept=ok,
                delta_U=ep - init,
                whole_s=tic - start,
                escorted_s=now() - tic,
            )
        )
        ends.append(x)
        choices.append(x if ok else starts[-1])
        if (t + 1) % 8 == 0:
            print(t + 1, "of 32", flush=True)
    np.savez_compressed(out / "states.npz", starts=starts, ends=ends, choices=choices)
    dump(out / "paths.csv", records)
    dump(out / "segments.csv", segments)
    dump(out / "reversal.csv", checks)
    meta = dict(
        openmm=mm.__version__,
        numpy=np.__version__,
        props=props,
        setup_s=setup - begin,
        total_s=now() - begin,
    )
    (out / "costs.json").write_text(json.dumps(meta, indent=2) + "\n")


if __name__ == "__main__":
    run(Path(sys.argv[1]))
