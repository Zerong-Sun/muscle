"""One CPU worker, never loads held-out reference trajectories."""

import hashlib
import sys
from pathlib import Path
from time import perf_counter as now

import numpy as np
import run31 as r

sys.path[:0] = [str(r.HERE.parent / "v8"), str(r.F / "internal")]
import trial  # noqa: E402
from system_md import app, load_domain, mm  # noqa: E402

PLATFORM = mm.Platform.getPlatformByName("CPU")
PROPS = dict(Threads="2", DeterministicForces="true")


def system(d, pairs, ca):
    assert mm.__version__ == "8.6.1"
    top, _ = load_domain(r.RAW, d)
    np.testing.assert_array_equal(ca, [a.index for a in top.atoms() if a.name == "CA"])
    # V8 also builds a steered clone with its own hard-coded 51st CA.
    # Only the raw, unsteered system is used. The clone must use valid indices.
    previous = trial.PAIRS
    try:
        trial.PAIRS = np.asarray(pairs) - 1
        return trial.make_system(mm, app, top, ca)[1]
    finally:
        trial.PAIRS = previous


def prep(out, d, plan, base, ca, raw, header):
    ctx = mm.Context(raw, mm.VerletIntegrator(0.002), PLATFORM, PROPS)

    def relax(x):
        t = now()
        ctx.setPositions(x)
        ctx.applyConstraints(1e-6)
        e0 = ctx.getState(energy=True).getPotentialEnergy()._value
        mm.LocalEnergyMinimizer.minimize(ctx, 10.0, 100)
        s = ctx.getState(energy=True, positions=True)
        y = s.getPositions(asNumpy=True)._value
        e1 = s.getPotentialEnergy()._value
        if not np.isfinite(y).all() or not np.isfinite([e0, e1]).all():
            raise ValueError("nonfinite coordinates or energy")
        return y, dict(before_kj_mol=e0, after_kj_mol=e1, elapsed_s=now() - t)

    a, ref = relax(base)
    ids = np.asarray(plan["valid"], int)
    with np.load(r.V29 / d / "pool.npz") as z:
        targets = z["target"][ids]
        pool = z["starts"]
    starts = np.empty((len(ids), len(base), 3))
    logs = []
    for k, i in enumerate(ids):
        starts[k], entry = relax(pool[i])
        logs.append(dict(id=int(i), **entry))
    archive = out / "minimized.npz"
    np.savez_compressed(archive, ids=ids, starts=starts, reference=a, ca=ca, target=targets)
    r.save(
        out / "minimized.json",
        dict(**header, reference=ref, records=logs, sha256=r.digest(archive)),
    )


def propagate(out, d, arm, ca, raw, header):
    mini = r.read(out / "minimized.json")
    assert mini["sha256"] == r.digest(out / "minimized.npz")
    assert mini["system_sha256"] == header["system_sha256"]
    with np.load(out / "minimized.npz") as z:
        ids = z["ids"] if arm == "deep" else np.arange(8)
        starts = z["starts"] if arm == "deep" else np.repeat(z["reference"][None], 8, axis=0)
    n = len(ids) * 2
    paths = np.empty((n, 6, len(ca), 3))
    thermo = np.empty((n, 6, 2))
    ends = np.empty((n, raw.getNumParticles(), 3))
    dof = 3 * raw.getNumParticles() - raw.getNumConstraints() - 3
    logs = []
    for k in range(n):
        i = int(ids[k // 2])
        phase = k % 2 + 1
        t = now()
        velocity, noise = [r.seed(d, i, phase, u) for u in range(2)]
        it = mm.LangevinMiddleIntegrator(320.0, 1.0, 0.002)
        it.setRandomNumberSeed(noise)
        it.setConstraintTolerance(1e-6)
        ctx = mm.Context(raw, it, PLATFORM, PROPS)
        ctx.setPositions(starts[k // 2])
        ctx.applyConstraints(1e-6)
        ctx.setVelocitiesToTemperature(320.0, velocity)
        ctx.applyVelocityConstraints(1e-6)
        for h in range(6):
            if h:
                it.step(50)
            s = ctx.getState(energy=True, positions=True)
            pos = s.getPositions(asNumpy=True)._value
            paths[k, h] = pos[ca]
            thermo[k, h] = [
                s.getPotentialEnergy()._value,
                2 * s.getKineticEnergy()._value / (0.00831446261815324 * dof),
            ]
            if not np.isfinite(pos).all() or not np.isfinite(thermo[k, h]).all():
                raise ValueError("nonfinite MD")
        ends[k] = pos
        del ctx, it
        logs.append(dict(id=i, phase=phase, velocity=velocity, noise=noise, elapsed_s=now() - t))
    archive = out / (arm + ".npz")
    np.savez_compressed(
        archive, ids=ids, target=np.where(ids < 4, 1, -1), paths=paths, ends=ends, thermo=thermo
    )
    r.save(
        out / (arm + ".json"),
        dict(**header, minimized=mini["sha256"], shots=logs, trajectories=r.digest(archive)),
    )


def run(phase, out):
    d = out.name
    plan = r.read(out / "plan.json")
    assert plan == r.plan(d)
    with np.load(r.source(d)) as f:
        base, ca = f["x0"], f["ca"]
    raw = system(d, plan["pairs"], ca)
    header = dict(
        openmm=mm.__version__,
        props=PROPS,
        numpy=np.__version__,
        plan=r.digest(out / "plan.json"),
        system_sha256=hashlib.sha256(mm.XmlSerializer.serialize(raw).encode()).hexdigest(),
    )
    if phase == "prep":
        prep(out, d, plan, base, ca, raw, header)
    elif phase in ("direct", "deep"):
        propagate(out, d, phase, ca, raw, header)
    else:
        raise ValueError(phase)


if __name__ == "__main__":
    run(sys.argv[1], Path(sys.argv[2]))
