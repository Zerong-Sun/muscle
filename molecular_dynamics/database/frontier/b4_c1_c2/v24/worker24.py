"""One fresh CPU process per arm. No reference trajectories are loaded."""

import json
import subprocess
import sys
from pathlib import Path
from time import perf_counter as now

import numpy as np
import run24 as r

sys.path.insert(0, str(r.HERE.parent / "v18"))
import physical18 as md  # noqa: E402


def prepare(root, ref, raw, top, ca, ids, arm):
    if arm == "direct" and root.name.startswith("extra"):
        with np.load(root.parent / "chosen-direct/correction.npz") as z:
            a = z["reference"]
        np.savez_compressed(root / "correction.npz", reference=a)
        return {i: a for i in ids}, [], 0.0
    ctx = md.mm.Context(raw, md.mm.VerletIntegrator(0.002), md.PLAT, md.PROPS)
    if arm == "direct":
        t = now()
        a = md.relax(ctx, ref)
        direct_s = now() - t
        assert np.isfinite(a).all()
        np.savez_compressed(root / "correction.npz", reference=a)
        return {i: a for i in ids}, [], direct_s
    with np.load(r.POOL / "pool.npz") as z:
        np.testing.assert_array_equal(ca, z["ca"])
        candidates = z["starts"]
        valid = z["valid"]
    rot = md.orbit(top)
    table = []
    logs = []
    relaxed = []
    starts = []
    taken = []
    source = {}
    for i in ids:
        if not valid[i]:
            continue
        t = now()
        y = md.relax(ctx, candidates[i])
        assert np.isfinite(y).all()
        mid = now()

        def energy(j, base=y):
            ctx.setPositions(md.rotate(base, rot, j * 2 * np.pi / md.N))
            return ctx.getState(energy=True).getPotentialEnergy()._value

        angle, trace, calls = md.draw(energy, r.seed(i, 0, 0))
        x = md.rotate(y, rot, angle * 2 * np.pi / md.N)
        end = now()
        check = json.loads(
            subprocess.check_output(
                [sys.argv[2], "-B", str(r.HERE / "run24.py"), "gate"],
                input=x.astype(np.float64).tobytes(),
            )
        )
        if check["ok"]:
            source[i] = x
        taken.append(i)
        starts.append(x)
        relaxed.append(y)
        logs.append(trace)
        table.append(
            dict(
                id=i,
                seed=r.seed(i, 0, 0),
                angle=angle,
                calls=calls,
                relax_s=mid - t,
                mh_s=end - mid,
                gate_s=now() - end,
                **check,
            )
        )
    np.savez_compressed(
        root / "correction.npz",
        ids=np.array(taken, int),
        starts=np.asarray(starts).reshape(-1, len(ref), 3),
        relaxed=np.asarray(relaxed).reshape(-1, len(ref), 3),
        logs=np.asarray(logs).reshape(-1, 64, 9),
        axis=rot[:2],
        moving=rot[2],
    )
    return source, table, 0.0


def run(root):
    root.mkdir(exist_ok=False)
    part, arm = root.name.split("-")
    plan = r.read(root.parent / "plan.json")
    assert root.name in plan["jobs"] and plan["pool"] == r.digest(r.POOL / "pool.npz")
    assert all(r.digest(r.HERE / name) == fp for name, fp in plan["files"].items())
    ids = [
        i for i in range(16) if (i in plan["draws"]["balanced"]["selected"]) == (part == "chosen")
    ]
    assert len(ids) == 8
    ref, ca, top, raw = md.prep()
    source, ledger, direct_s = prepare(root, ref, raw, top, ca, ids, arm)
    selected = list(source)
    allocation = dict(
        plan=r.digest(root.parent / "plan.json"),
        attempts=ids,
        selected=selected,
        records=[dict(id=i, p=0.5) for i in ids],
        correction=r.digest(root / "correction.npz"),
    )
    r.save(root / "allocation.json", allocation)
    dof = 3 * len(ref) - raw.getNumConstraints() - 3
    jobs = [(i, phase) for i in selected for phase in (1, 2)]
    paths = np.empty((len(jobs), 11, len(ca), 3))
    thermo = np.empty((len(jobs), 11, 2))
    ends = np.empty((len(jobs), len(ref), 3))
    shots = []
    for k, (i, j) in enumerate(jobs):
        t = now()
        it = md.mm.LangevinMiddleIntegrator(320.0, 1.0, 0.002)
        it.setRandomNumberSeed(r.seed(i, j, 1))
        it.setConstraintTolerance(1e-6)
        ctx = md.mm.Context(raw, it, md.PLAT, md.PROPS)
        ctx.setPositions(source[i])
        ctx.applyConstraints(1e-6)
        ctx.setVelocitiesToTemperature(320.0, r.seed(i, j, 0))
        ctx.applyVelocityConstraints(1e-6)
        for h in range(11):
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
        ends[k] = pos
        del ctx, it
        shots.append(
            dict(
                id=i, phase=j, velocity=r.seed(i, j, 0), noise=r.seed(i, j, 1), elapsed_s=now() - t
            )
        )
    np.savez_compressed(
        root / (arm + ".npz"), paths=paths, thermo=thermo, ends=ends, ids=np.asarray(selected, int)
    )
    log = dict(
        openmm=md.mm.__version__,
        props=md.PROPS,
        numpy=np.__version__,
        decision=r.digest(root / "allocation.json"),
        trajectories=r.digest(root / (arm + ".npz")),
        shots=shots,
        ledger=ledger,
        direct_relax_s=direct_s,
        system=r.hashlib.sha256(md.mm.XmlSerializer.serialize(raw).encode()).hexdigest(),
    )
    r.save(root / (arm + ".json"), log)


if __name__ == "__main__":
    run(Path(sys.argv[1]))
