"""Prospective extension within the post-selected top amplitude group."""

import hashlib
import json
import sys
from pathlib import Path
from time import perf_counter as now

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT / "v18"))
BASE = ROOT / "v26/results"
IDS = (3, 7, 11)


def seed(i, r, j):
    return 1 + int(np.random.SeedSequence([2026123128, i, r, j]).generate_state(1)[0]) % 2147483646


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def launch(out):
    t0 = now()
    import physical18 as md

    mm = md.mm
    out.mkdir(exist_ok=False)
    files = [
        HERE / "PROTOCOL.md",
        Path(__file__),
        BASE / "corrected.npz",
        BASE / "pool.npz",
        ROOT / "v18/physical18.py",
    ]
    freeze = {p.name: sha(p) for p in files}
    (out / "freeze.json").write_text(json.dumps(freeze, indent=2) + "\n")
    x, ca, _, raw = md.prep()
    with np.load(BASE / "corrected.npz") as z:
        prior = z["starts"][z["ids"].tolist().index(7)]
    with np.load(BASE / "pool.npz") as z:
        bank = z["paths"][:, -1]
    ctx = mm.Context(raw, mm.VerletIntegrator(0.002), md.PLAT, md.PROPS)
    t1 = now()
    ref = md.relax(ctx, x)
    t2 = now()
    source = {i: prior if i == 7 else md.relax(ctx, bank[i]) for i in IDS}
    del ctx
    t3 = now()
    ledger = []
    paths = []
    ends = []
    energy = []
    starts = []
    for idx, i in enumerate(IDS):
        for r in (1, 2):
            for arm in ["direct", "joint"] if (idx + r) % 2 else ["joint", "direct"]:
                tick = now()
                it = mm.LangevinMiddleIntegrator(320.0, 1.0, 0.002)
                it.setConstraintTolerance(1e-6)
                it.setRandomNumberSeed(seed(i, r, 1))
                ctx = mm.Context(raw, it, md.PLAT, md.PROPS)
                start = source[i] if arm == "joint" else ref
                ctx.setPositions(start)
                ctx.applyConstraints(1e-6)
                ctx.setVelocitiesToTemperature(320.0, seed(i, r, 0))
                ctx.applyVelocityConstraints(1e-6)
                positions = []
                thermo = []
                for frame in range(51):
                    if frame:
                        it.step(50)
                    st = ctx.getState(positions=True, energy=True)
                    x = st.getPositions(asNumpy=True)._value
                    if not np.isfinite(x).all():
                        raise ValueError((i, r, arm, frame))
                    positions.append(x[ca])
                    thermo.append([st.getPotentialEnergy()._value, st.getKineticEnergy()._value])
                paths.append(positions)
                ends.append(x)
                starts.append(start)
                energy.append(thermo)
                del ctx, it
                ledger.append(
                    dict(
                        id=i,
                        rep=r,
                        arm=arm,
                        velocity=seed(i, r, 0),
                        noise=seed(i, r, 1),
                        elapsed_s=now() - tick,
                    )
                )
                print(i, r, arm, round(now() - t0, 2), flush=True)
    np.savez_compressed(
        out / "shots.npz", starts=starts, paths=paths, ends=ends, energy=energy, ca=ca
    )
    meta = dict(
        shots=ledger,
        openmm=mm.__version__,
        props=md.PROPS,
        setup_s=t1 - t0,
        prep_direct_s=t2 - t1,
        prep_joint_s=t3 - t2,
        total_s=now() - t0,
    )
    (out / "timing.json").write_text(json.dumps(meta, indent=2) + "\n")


if __name__ == "__main__":
    launch(Path(sys.argv[1]))
