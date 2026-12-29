"""Run the union of frozen slots once. No reference data and no adaptive replacement."""

from time import perf_counter as now
from time import process_time

start = now()
# ruff: noqa: E402
import sys
from pathlib import Path

import numpy as np
from common import DESIGN, HERE, INT, check, digest, read, runs, stamp
from system_md import create, mm

sys.path.insert(0, str(INT.parent / "generation"))
from produce import relax  # noqa: E402


def correct(folder, domain, seed, pool):
    t0, c0 = now(), process_time()
    check(folder / "frozen.json")
    plans = read(folder / "picks.json")["selected"]
    ids = sorted({p["id"] for p in plans})
    steps = {i: max(p["steps"] for p in plans if p["id"] == i) for i in ids}
    with np.load(HERE / "inputs" / (domain + ".npz")) as z:
        x, ca = z["x0"], z["ca"]
    with np.load(folder / "pool.npz") as z:
        xyz = z["xyz"]
    # One context and a continuous thermostat stream per pool, frozen traversal order.
    stream = seed * 100 + DESIGN["domains"].index(domain) * 2 + int(pool == "mixed")
    top, ctx, it, props = create(INT / "data", domain, stream, x)
    state = ctx.getState(positions=True, energy=True, forces=True)
    np.testing.assert_array_equal(state.getPositions(asNumpy=True)._value, x)
    u0 = state.getPotentialEnergy()._value
    f0 = np.linalg.norm(state.getForces(asNumpy=True)._value, axis=1).max()
    system = ctx.getSystem()
    nc = system.getNumConstraints()
    a, b, length = zip(*(system.getConstraintParameters(k) for k in range(nc)), strict=False)
    lengths = np.array([d._value for d in length])
    dof = 3 * len(x) - nc - 3
    assert any(isinstance(f, mm.CMMotionRemover) for f in system.getForces())
    setup = now() - t0
    rows = []
    stride = DESIGN["sample_stride"]
    for i in ids:
        t, c = now(), process_time()
        velocity = stream * 100 + i + 1
        row = dict(id=i, velocity_seed=velocity, stream_seed=stream, steps=0, error="")
        log = folder / f"md_{i:02d}.json"
        if log.exists():
            raise FileExistsError(log)
        try:
            ctx.setStepCount(0)
            ctx.setTime(0.0)
            placed, rec = relax(ctx, x, xyz[i], u0, f0)
            row.update(rec)
            ctx.setVelocitiesToTemperature(DESIGN["temperature_K"], velocity)
            ctx.applyVelocityConstraints(1e-6)
            row["prepare_s"] = now() - t
            frames, potential, temp = [], [], []
            for step in range(stride, steps[i] + 1, stride):
                it.step(stride)
                st = ctx.getState(positions=True, energy=True)
                frames.append(st.getPositions(asNumpy=True)._value)
                potential.append(st.getPotentialEnergy()._value)
                temp.append(2 * st.getKineticEnergy()._value / (0.00831446261815324 * dof))
                if step % 100 == 0:
                    row[f"through_{step}_s"] = now() - t
            y = np.array(frames)
            if not (np.isfinite(y).all() and np.isfinite([temp, potential]).all()):
                raise ValueError("Nonfinite state")
            err = abs(np.linalg.norm(y[:, a] - y[:, b], axis=-1) - lengths).max()
            if err > 1e-5:
                raise ValueError("Constraint violation")
            np.savez_compressed(
                folder / f"md_{i:02d}.npz",
                placed=placed,
                ca_xyz=y[:, ca],
                xyz=y.astype(np.float32),
                temperature_K=temp,
                potential_kj_mol=potential,
            )
            row.update(
                steps=steps[i], max_constraint_nm=float(err), min_K=min(temp), max_K=max(temp)
            )
        except (mm.OpenMMException, RuntimeError, ValueError) as exc:
            row["error"] = str(exc)
        row.update(wall_s=now() - t, cpu_s=process_time() - c)
        stamp(row, log)
        rows.append(row)
    stamp(
        dict(
            setup_s=setup,
            total_s=now() - t0,
            cpu_s=process_time() - c0,
            properties=props,
            version=mm.__version__,
            numpy=np.__version__,
            kind="single OpenCL context, sorted id",
            stream_seed=stream,
            ids=ids,
        ),
        folder / "physical.json",
    )
    print(
        folder.name,
        len(ids),
        "paths",
        sum(r["steps"] for r in rows),
        "steps",
        round(now() - t0, 2),
        "s",
        sum(bool(r["error"]) for r in rows),
        "errors",
        flush=True,
    )


if __name__ == "__main__":
    out, pool = Path(sys.argv[1]), sys.argv[2]
    check(out / (pool + ".lock.json"))
    assert pool in DESIGN["pools"]
    for folder, args in runs(out, [pool]):
        correct(folder, **args)
    wall = now() - start
    stamp(
        {
            str(p.relative_to(out)): digest(p)
            for d, _ in runs(out, [pool])
            for p in sorted(d.iterdir())
        },
        out / (pool + ".physical.json"),
    )
    stamp(
        dict(elapsed_s=wall, through_hash_s=now() - start, cpu_s=process_time()),
        out / (pool + ".clock.json"),
    )
