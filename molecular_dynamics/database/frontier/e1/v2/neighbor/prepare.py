"""CPU-only input preparation for N02. Freeze coordinates before any timing."""
from hashlib import sha256
import json
import os
from pathlib import Path
import sys
from time import perf_counter

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]/"v1/neighbor"))
import audit
from audit import mm, np

SEEDS = [202, 303, 404]
GRIDS = {"water": (28, 32, 27), "villin": (42, 40, 36)}


def topology(case):
    system, pos, box, pure, light, exc = audit.topology(case)
    nb, = [f for f in system.getForces() if isinstance(f, mm.NonbondedForce)]
    charges = np.asarray([nb.getParticleParameters(i)[0]._value for i in range(len(pure))], dtype=np.float32)
    tagged = np.isin(charges, np.array([.417, .4275, .4102], dtype=np.float32))
    assert np.array_equal(tagged, pure)
    assert np.array_equal(light, np.array([1/system.getParticleMass(i)._value > .5 for i in range(len(pure))]))
    return system, pos, nb


def record(out, case, seed):
    t = perf_counter()
    system, pos, nb = topology(case)
    source = sha256(mm.XmlSerializer.serialize(system).encode()).hexdigest()
    p = mm.Platform.getPlatformByName("Reference")
    it = mm.VerletIntegrator(.002)
    it.setConstraintTolerance(1e-6)
    ctx = mm.Context(system, it, p)
    if case == "villin":
        original = "v2" if seed == 202 else "v9"
        with np.load(audit.GPU/original/f"initial_{seed}.npz") as z:
            ctx.setPositions(z["x"])
            ctx.setVelocities(z["v"])
    else:
        ctx.setPositions(pos)
        ctx.applyConstraints(1e-6)
        ctx.setVelocitiesToTemperature(300*mm.unit.kelvin, seed)
        ctx.applyVelocityConstraints(1e-6)
    it.step(4)
    st = ctx.getState(positions=True, velocities=True)
    x = st.getPositions(asNumpy=True)._value.astype("<f4")
    v = st.getVelocities(asNumpy=True)._value.astype("<f4")
    del ctx, it
    nb.setPMEParameters(3.12341327434, *(2*g for g in GRIDS[case]))
    ref = mm.Context(system, mm.VerletIntegrator(.002), p)
    ref.setPositions(x.astype(float))
    state = ref.getState(energy=True, forces=True)
    f, u = state.getForces(asNumpy=True)._value, state.getPotentialEnergy()._value
    assert np.isfinite(f).all() and np.isfinite(u)
    path = out/f"{case}_{seed}.npz"
    np.savez_compressed(path, x=x, v=v, f=f, u=u)
    return dict(case=case, seed=seed, wall_s=perf_counter()-t, system=source,
                file=path.name, sha256=sha256(path.read_bytes()).hexdigest())


if __name__ == "__main__":
    out = Path(sys.argv[1])
    out.mkdir()
    rows = []
    for case in GRIDS:
        for seed in SEEDS:
            row = record(out, case, seed)
            print(row, flush=True)
            rows.append(row)
    (out/"inputs.json").write_text(json.dumps(rows, indent=2)+"\n")
