"""Single-role OpenMM worker. Each new launch has its own integrator and velocities."""

import hashlib
import json
import sys
from pathlib import Path
from time import perf_counter as now

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "v15"), str(ROOT / "v8"), str(ROOT.parent / "internal")]
from kernel15 import N, draw  # noqa: E402
from run15 import orbit, rotate  # noqa: E402
from system_md import app, load_domain, mm  # noqa: E402
from trial import A, make_system  # noqa: E402

PLAT = mm.Platform.getPlatformByName("CPU")
PROPS = {"Threads": "2", "DeterministicForces": "true"}


def seed(i, phase, stream):
    return (
        1
        + int(np.random.SeedSequence([2026123118, i, phase, stream]).generate_state(1)[0])
        % 2147483646
    )


def prep():
    with np.load(A) as f:
        x, ca = f["x0"], f["ca"]
    top, _ = load_domain(ROOT.parent / "internal/data", "1gcyA02")
    assert mm.__version__ == "8.6.1"
    return x, ca, top, make_system(mm, app, top, ca)[1]


def relax(ctx, x):
    ctx.setPositions(x)
    ctx.applyConstraints(1e-6)
    mm.LocalEnergyMinimizer.minimize(ctx, 10.0, 100)
    return ctx.getState(positions=True).getPositions(asNumpy=True)._value


def correct(root):
    x, ca, top, raw = prep()
    rot = orbit(top)
    ctx = mm.Context(raw, mm.VerletIntegrator(0.002), PLAT, PROPS)
    paths = np.load(root / "paths.npz")["paths"]
    meta = json.loads((root / "geometry.json").read_text())["candidates"]
    ids = []
    starts = []
    logs = []
    relaxed = []
    ledger = []
    for i, record in enumerate(meta):
        if not all(n["ok"] for n in record["nodes"]):
            continue
        t = now()
        y = relax(ctx, paths[i, -1])

        def energy(j, base=y):
            ctx.setPositions(rotate(base, rot, j * 2 * np.pi / N))
            return ctx.getState(energy=True).getPotentialEnergy()._value

        mid = now()
        j, trace, calls = draw(energy, seed(i, 3, 0))
        ids.append(i)
        starts.append(rotate(y, rot, j * 2 * np.pi / N))
        logs.append(trace)
        relaxed.append(y)
        ledger.append(dict(id=i, relax_s=mid - t, mh_s=now() - mid, angle=j, energy_calls=calls))
    np.savez_compressed(
        root / "corrected.npz",
        ids=np.array(ids, int),
        starts=starts,
        logs=logs,
        relaxed=relaxed,
        axis=rot[:2],
        moving=rot[2],
    )
    (root / "mh.json").write_text(json.dumps(ledger, indent=2) + "\n")


def launch(root, arm):
    x, ca, top, raw = prep()
    pilot = arm == "pilot"
    decision = root / ("screen.json" if pilot else "allocation.json")
    digest = hashlib.sha256(decision.read_bytes()).hexdigest()
    ids = json.loads(decision.read_text())["selected"]
    if arm == "direct":
        ctx = mm.Context(raw, mm.VerletIntegrator(0.002), PLAT, PROPS)
        ref = relax(ctx, x)
        source = {i: ref for i in ids}
        del ctx
    else:
        with np.load(root / "corrected.npz") as z:
            source = dict(zip(z["ids"], z["starts"], strict=True))
    n = 2 if pilot else 10
    dof = 3 * len(x) - raw.getNumConstraints() - 3
    jobs = [(i, r) for i in ids for r in ([0] if pilot else [1, 2])]
    paths = np.empty((len(jobs), n + 1, len(ca), 3))
    thermo = np.empty((len(jobs), n + 1, 2))
    ends = []
    stats = []
    for k, (i, r) in enumerate(jobs):
        t = now()
        it = mm.LangevinMiddleIntegrator(320.0, 1.0, 0.002)
        it.setRandomNumberSeed(seed(i, r, 1))
        it.setConstraintTolerance(1e-6)
        ctx = mm.Context(raw, it, PLAT, PROPS)
        ctx.setPositions(source[i])
        ctx.applyConstraints(1e-6)
        ctx.setVelocitiesToTemperature(320.0, seed(i, r, 0))
        ctx.applyVelocityConstraints(1e-6)
        for h in range(n + 1):
            if h:
                it.step(50)
            st = ctx.getState(energy=True, positions=True)
            pos = st.getPositions(asNumpy=True)._value
            paths[k, h] = pos[ca]
            thermo[k, h] = [
                st.getPotentialEnergy()._value,
                2 * st.getKineticEnergy()._value / (0.00831446261815324 * dof),
            ]
            if not np.isfinite(pos).all() or not np.isfinite(thermo[k, h]).all():
                raise ValueError("nonfinite MD")
        ends.append(pos)
        del ctx, it
        stats.append(
            dict(id=i, phase=r, velocity=seed(i, r, 0), noise=seed(i, r, 1), elapsed_s=now() - t)
        )
    np.savez_compressed(root / f"{arm}.npz", paths=paths, thermo=thermo, ends=ends, ids=ids)
    (root / f"{arm}.json").write_text(
        json.dumps(
            dict(
                shots=stats,
                decision=digest,
                openmm=mm.__version__,
                numpy=np.__version__,
                props=PROPS,
            ),
            indent=2,
        )
        + "\n"
    )


if __name__ == "__main__":
    folder = Path(sys.argv[1])
    if sys.argv[2] == "correct":
        correct(folder)
    else:
        launch(folder, sys.argv[2])
