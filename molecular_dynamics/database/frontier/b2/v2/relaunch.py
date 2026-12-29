"""Relaunch each surviving branch twice, sharing checks between prefixes."""

import csv
import sys
from pathlib import Path
from time import perf_counter as now
from time import process_time

import numpy as np
from select_checks import selections
from setup_b2 import DESIGN, INT, V1, check, digest, stamp, table

# isort: split
from system_md import create, mm


def nominate(root):
    # Union by physical branch. No selection on the basis of reference scores.
    unique = {}
    with (root / "selections.csv").open() as f:
        for r in csv.DictReader(f):
            if not int(r["kept_group"]):
                continue
            key = (r["domain"], r["pool"], int(r["seed"]), int(r["id"]))
            unique.setdefault(key, []).append(r["arm"] + "/" + r["policy"])
    return [
        dict(domain=n, pool=p, seed=s, id=i, policies=unique[n, p, s, i])
        for n, p, s, i in sorted(unique)
    ]


def run(root):
    t0, c0 = now(), process_time()
    check(root / "physical.json")
    check(root / "frozen.json")
    table(root / "selections.csv", selections(root))
    out = root / "challenge"
    out.mkdir()
    rows = nominate(root)
    stamp(
        dict(
            branches=rows,
            replicas=2,
            steps=500,
            stride=20,
            dt_ps=0.002,
            source=digest(root / "selections.csv"),
            windows=[100, 200, 500],
            gate="Same buffered group on original path and last three samples of both launches",
            version=mm.__version__,
        ),
        out / "plan.json",
    )
    for j, n in enumerate(DESIGN["domains"]):
        cases = [(k, r) for k, r in enumerate(rows) if r["domain"] == n]
        if not cases:
            continue
        for rep in (1, 2):
            t = now()
            stream = 43000 + 10 * j + rep
            with np.load(V1 / "inputs" / f"{n}.npz") as a:
                x, ca = a["x0"], a["ca"]
            _, ctx, it, props = create(INT / "data", n, stream, x)
            system = ctx.getSystem()
            bonds = [system.getConstraintParameters(i) for i in range(system.getNumConstraints())]
            ia, ib, d = zip(*bonds, strict=True)
            d = np.array([u._value for u in d])
            setup = now() - t
            for k, r in cases:
                tick, cpu = now(), process_time()
                folder = root / f"{n}_{r['seed']}_{r['pool']}"
                with np.load(folder / f"md_{r['id']:02d}.npz") as z:
                    start = z["placed"]
                prefix = out / f"case_{k:03d}_{rep}"
                vel = stream * 1000 + k
                row = dict(
                    index=k, rep=rep, stream_seed=stream, velocity_seed=vel, steps=0, error=""
                )
                try:
                    ctx.setTime(0.0)
                    ctx.setStepCount(0)
                    ctx.setPositions(start)
                    ctx.setVelocitiesToTemperature(320.0, vel)
                    ctx.applyVelocityConstraints(1e-6)
                    y, energies = [], []
                    for step in range(20, 501, 20):
                        it.step(20)
                        st = ctx.getState(positions=True, energy=True)
                        y.append(st.getPositions(asNumpy=True)._value)
                        energies.append(st.getPotentialEnergy()._value)
                        if step in (100, 200, 500):
                            row[f"through_{step}_s"] = now() - tick
                    y = np.array(y)
                    err = abs(np.linalg.norm(y[:, ia] - y[:, ib], axis=2) - d).max()
                    if not np.isfinite(y).all() or not np.isfinite(energies).all() or err > 1e-5:
                        raise ValueError("Non-finite or constraint error")
                    np.savez_compressed(
                        prefix.with_suffix(".npz"),
                        ca_xyz=y[:, ca],
                        u_kj_mol=energies,
                        last_xyz=y[-1],
                    )
                    row.update(steps=500, max_constraint_nm=float(err))
                except (RuntimeError, ValueError, mm.OpenMMException) as exc:
                    row["error"] = str(exc)
                row.update(wall_s=now() - tick, cpu_s=process_time() - cpu)
                stamp(row, prefix.with_suffix(".json"))
            stamp(dict(setup_s=setup, total_s=now() - t, properties=props), out / f"{n}_{rep}.json")
            print(n, rep, len(cases), round(now() - t, 2), flush=True)
            del it, ctx
    stamp(dict(wall_s=now() - t0, cpu_s=process_time() - c0), out / "clock.json")
    stamp({p.name: digest(p) for p in sorted(out.iterdir())}, out / "locked.json")


if __name__ == "__main__":
    run(Path(sys.argv[1]))
