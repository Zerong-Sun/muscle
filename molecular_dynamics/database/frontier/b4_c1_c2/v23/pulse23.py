"""Reversible constrained Hamiltonian pulse proposals on recorded MD endpoints."""

import csv
import hashlib
import json
import sys
from pathlib import Path
from time import perf_counter as now

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "v18"))
DATA = HERE.parent / "v19/results/data.npz"
CENTERS = np.array([[0.75, 0.59, 0.66], [1.04, 0.94, 1.08]])
SEED = 2026123123
K = (0.0, 500.0, 4000.0)
N = 16
L = 10
RT = 0.00831446261815324 * 320
PAIRS = np.array([[24, 50], [25, 50], [27, 50]])


def direction(d):
    a = -np.sum((d[None, :] - CENTERS) ** 2, axis=1) / (2 * 0.14**2)
    w = np.exp(a - a.max())
    return 0.05 + 0.9 * w / w.sum()


def label(d):
    return int(np.all(d >= 0.83)) - int(np.all(d < 0.77))


def distances(x, ca):
    i, j = ca[PAIRS].T
    return np.linalg.norm(x[i] - x[j], axis=-1)


def potential(d, par):
    return 0.5 * par[0] * np.sum((d - par[1:]) ** 2)


def schedule(arm, di):
    t = (np.arange(N) + 0.5) / N
    u = t * t * (3 - 2 * t)
    a = np.column_stack(
        (K[arm] * np.sin(np.pi * t) ** 2, CENTERS[0] + u[:, None] * (CENTERS[1] - CENTERS[0]))
    )
    return a[::-1] if di else a


def setup(md):
    mm = md.mm
    _, ca, _, raw = md.prep()
    for idx, f in enumerate(raw.getForces()):
        if isinstance(f, mm.CMMotionRemover):
            raw.removeForce(idx)
            break
    force = mm.CustomBondForce("0.5*spring*(r-u0*c0-u1*c1-u2*c2)^2")
    for name in ["spring", "u0", "u1", "u2"]:
        force.addGlobalParameter(name, 0.0)
    for name in ["c0", "c1", "c2"]:
        force.addPerBondParameter(name)
    for k, (i, j) in enumerate(ca[PAIRS]):
        force.addBond(int(i), int(j), np.eye(3)[k])
    force.setForceGroup(1)
    raw.addForce(force)
    it = mm.CustomIntegrator(0.001)
    it.setConstraintTolerance(1e-9)
    it.setKineticEnergyExpression("0.5*m*v*v")
    it.addPerDofVariable("tmp", 0)
    it.addComputePerDof("v", "v+0.5*dt*f/m")
    it.addComputePerDof("x", "x+dt*v")
    it.addComputePerDof("tmp", "x")
    it.addConstrainPositions()
    it.addComputePerDof("v", "v+(x-tmp)/dt+0.5*dt*f/m")
    it.addConstrainVelocities()
    ctx = mm.Context(raw, it, md.PLAT, dict(md.PROPS, Threads="1"))
    return ca, ctx, it


def draw(ordinal, d):
    rng = np.random.default_rng([SEED, ordinal])
    seed = int(rng.integers(1, 2147483647))
    di = int(rng.choice(2, p=direction(d)))
    return seed, di, float(rng.random())


def snap(ctx):
    st = ctx.getState(positions=True, velocities=True, energy=True, groups={0})
    return (
        st.getPositions(asNumpy=True)._value,
        st.getVelocities(asNumpy=True)._value,
        st.getPotentialEnergy()._value,
        st.getKineticEnergy()._value,
    )


def propagate(ctx, it, params, ca, record):
    d = []
    for par in params:
        for name, value in zip(("spring", "u0", "u1", "u2"), par, strict=True):
            ctx.setParameter(name, value)
        it.step(L)
        if record:
            pos = ctx.getState(positions=True).getPositions(asNumpy=True)._value
            d.append(distances(pos, ca))
    ctx.setParameter("spring", 0.0)
    return d


def work(path, params):
    return sum(potential(path[j], p) - potential(path[j + 1], p) for j, p in enumerate(params))


def details(d, arm, di, dh, u):
    q = 0.5 if not arm else direction(d[0])[di]
    r = 0.5 if not arm else direction(d[-1])[1 - di]
    a = min(0.0, -dh / RT + np.log(r / q))
    return dict(
        source=label(d[0]),
        target=label(d[-1]),
        forward=q,
        reverse=r,
        log_alpha=a,
        accepted=int(np.log(u) < a),
        displacement=np.linalg.norm(d[-1] - d[0]),
        peak_nm=np.max(np.linalg.norm(d - d[0], axis=-1)),
    )


def run(out):
    start = now()
    import physical18 as md

    out.mkdir(exist_ok=False)
    ca, ctx, it = setup(md)
    with np.load(DATA) as f:
        xs = f["inputs"][:32]
        np.testing.assert_array_equal(f["ca"], ca)
    rows = []
    ds = []
    ends = []
    starts = []
    mom = []
    terminal = []
    setup_s = now() - start
    for t, base in enumerate(xs):
        t0 = now()
        ctx.setPositions(base)
        ctx.applyConstraints(1e-9)
        x = ctx.getState(positions=True).getPositions(asNumpy=True)._value
        d0 = distances(x, ca)
        seed, di, u = draw(t, d0)
        ctx.setVelocitiesToTemperature(320.0, seed)
        ctx.applyVelocityConstraints(1e-9)
        _, v, e0, k0 = snap(ctx)
        starts.append(x)
        mom.append(v)
        shared = now() - t0
        for arm in np.roll(np.arange(3), t % 3).tolist():
            tic = now()
            params = schedule(arm, di)
            ctx.setPositions(x)
            ctx.setVelocities(v)
            d = np.array([d0, *propagate(ctx, it, params, ca, True)])
            y, w, e1, k1 = snap(ctx)
            dh = (e1 - e0) + (k1 - k0)
            force_work = work(d, params)
            if not np.isfinite([dh, force_work]).all():
                raise ValueError((t, arm))
            info = details(d, arm, di, dh, u)
            fw = now() - tic
            toc = now()
            ctx.setVelocities(-w)
            propagate(ctx, it, params[::-1], ca, False)
            xr, vr, _, _ = snap(ctx)
            rows.append(
                dict(
                    frame=t,
                    arm=arm,
                    k=K[arm],
                    seed=seed,
                    direction=di,
                    u=u,
                    e0=e0,
                    k0=k0,
                    e1=e1,
                    k1=k1,
                    delta_H=dh,
                    switch_work=force_work,
                    integration_error=dh - force_work,
                    **info,
                    back_nm=np.max(abs(xr - x)),
                    back_velocity=np.max(abs(vr + v)),
                    shared_s=shared,
                    forward_s=fw,
                    reverse_s=now() - toc,
                )
            )
            ds.append(d)
            ends.append(y)
            terminal.append(w)
        if (t + 1) % 4 == 0:
            print(t + 1, round(now() - start, 2), flush=True)
    np.savez_compressed(
        out / "states.npz",
        ca=ca,
        starts=starts,
        initial_vel=mom,
        profiles=ds,
        ends=ends,
        terminal_vel=terminal,
    )
    with (out / "paths.csv").open("x") as f:
        writer = csv.DictWriter(f, rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    meta = dict(
        source_sha256=hashlib.sha256(DATA.read_bytes()).hexdigest(),
        openmm=md.mm.__version__,
        numpy=np.__version__,
        cpu_threads=1,
        setup_s=setup_s,
        total_s=now() - start,
    )
    (out / "timing.json").write_text(json.dumps(meta, indent=2) + "\n")


if __name__ == "__main__":
    run(Path(sys.argv[1]))
