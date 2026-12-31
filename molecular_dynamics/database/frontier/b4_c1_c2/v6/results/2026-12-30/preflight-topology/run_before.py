"""Two cold OpenMM workers. The closed structure is not loaded until separate scoring."""

import argparse
import hashlib
import json
import os
import random
import subprocess
import sys
from pathlib import Path
from time import perf_counter

HERE = Path(__file__).resolve().parent
OUT = HERE / "results/2026-12-30/AdK-006"
PARTS = ("prepare", "direct", "jump")


def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def dump(p, x):
    with p.open("x") as f:
        json.dump(x, f, indent=2, allow_nan=False)
        f.write("\n")


def read(p):
    return json.loads(p.read_text())


def prepare(out):
    import numpy as np
    import openmm as mm
    from openmm import app, unit

    random.seed(2026123067)
    initial = app.PDBFile(str(HERE / "input/4AKE.pdb"))
    ff = app.ForceField("amber14/protein.ff14SB.xml", "implicit/obc2.xml")
    model = app.Modeller(initial.topology, initial.positions)
    model.addHydrogens(ff, pH=7.0, platform=mm.Platform.getPlatformByName("CPU"))
    owner = np.array([a.residue.index for a in model.topology.atoms()])
    ca = np.array([a.index for a in model.topology.atoms() if a.name == "CA"])
    assert len(owner) == 3341 and len(ca) == 214
    with (out / "initial.pdb").open("x") as f:
        app.PDBFile.writeFile(model.topology, model.positions, f)
    xyz = model.positions.value_in_unit(unit.nanometer)
    system = ff.createSystem(model.topology, nonbondedMethod=app.NoCutoff, constraints=app.HBonds)
    # Save the full precision start. The force field is rebuilt from identical atom names.
    with (out / "initial.npz").open("xb") as f:
        np.savez_compressed(
            f,
            x=xyz,
            owner=owner,
            ca=ca,
            bonds=[(a.index, b.index) for a, b in model.topology.bonds()],
        )
    dump(
        out / "setup.json",
        dict(
            openmm=mm.__version__,
            numpy=np.__version__,
            system=hashlib.sha256(mm.XmlSerializer.serialize(system).encode()).hexdigest(),
            ca=len(ca),
            n=len(owner),
        ),
    )


def worker(out, arm):
    import numpy as np
    import openmm as mm
    from openmm import app, unit

    t = perf_counter()
    with np.load(out / "initial.npz") as d:
        x, owner, ca = d["x"], d["owner"], d["ca"]
    top = app.PDBFile(str(out / "initial.pdb")).topology
    ff = app.ForceField("amber14/protein.ff14SB.xml", "implicit/obc2.xml")
    system = ff.createSystem(top, nonbondedMethod=app.NoCutoff, constraints=app.HBonds)
    identity = hashlib.sha256(mm.XmlSerializer.serialize(system).encode()).hexdigest()
    assert read(out / "setup.json")["system"] == identity, "topology differs"
    integ = mm.LangevinMiddleIntegrator(300.0, 1.0, 0.002)
    integ.setConstraintTolerance(1e-6)
    integ.setRandomNumberSeed(93712 if arm == "jump" else 93121)
    platform = mm.Platform.getPlatformByName("OpenCL")
    ctx = mm.Context(system, integ, platform, {"DeviceIndex": "0", "Precision": "single"})
    prop = {p: platform.getPropertyValue(ctx, p) for p in platform.getPropertyNames()}
    t1 = perf_counter()
    plan = []
    if arm == "jump":
        import generate as g

        curves = g.paths(x[ca])
        scores = np.array([g.score(p) for p in curves])
        chosen, q = g.lottery(scores)
        with (out / "proposals.npz").open("xb") as f:
            np.savez_compressed(f, curves=curves, scores=scores, chosen=chosen, probability=q)
        for i in chosen:
            for node in (5, 11, 16):
                goal = g.lift(x[ca], curves[i, node], x, owner)
                plan.append((int(i), node, goal, 2 if node == 16 else 1, 5))
    else:
        plan.append((-1, 0, x, 3, 20))
    t2 = perf_counter()
    times = dict(setup=t1 - t, generate_and_select=t2 - t1, minimize=0.0, simulate=0.0)
    pos, vel = unit.nanometer, unit.kilojoule_per_mole

    def snapshot():
        state = ctx.getState(positions=True, energy=True)
        coordinates = state.getPositions(asNumpy=True).value_in_unit(pos).copy()
        potential = state.getPotentialEnergy().value_in_unit(vel)
        if not np.isfinite(coordinates).all() or not np.isfinite(potential):
            raise ValueError("non-finite molecular state")
        return coordinates, potential

    ledger = []
    for i, node, goal, n, nframes in plan:
        tic = perf_counter()
        ctx.setPositions(goal * pos)
        mm.LocalEnergyMinimizer.minimize(ctx, 20, 250)
        start, e0 = snapshot()
        times["minimize"] += perf_counter() - tic
        for replica in range(n):
            launch = perf_counter()
            ctx.setTime(0.0)
            ctx.setStepCount(0)
            ctx.setPositions(start * pos)
            seed = (14501 if arm == "jump" else 42301) + len(ledger)
            ctx.setVelocitiesToTemperature(300.0, seed)
            ctx.applyVelocityConstraints(1e-6)
            energies, frames = [], []
            for _ in range(nframes):
                integ.step(50)
                coords, e = snapshot()
                energies.append(e)
                frames.append(coords[ca])
            times["simulate"] += perf_counter() - launch
            file = out / f"{arm}-{len(ledger):02d}.npz"
            with file.open("xb") as f:
                np.savez_compressed(
                    f, initial=start, final=coords, ca_frames=frames, potential=energies
                )
            ledger.append(
                dict(
                    path=i,
                    node=node,
                    replica=replica,
                    velocity_seed=seed,
                    initial_energy=e0,
                    final_energy=e,
                    steps=nframes * 50,
                    file=file.name,
                    sha=digest(file),
                )
            )
            print(
                arm, i, node, replica, round(e0), round(e), round(perf_counter() - t, 3), flush=True
            )
    assert sum(r["steps"] for r in ledger) == 3000
    dump(out / f"{arm}.json", dict(clocks=times, rows=ledger, system=identity, platform=prop))


def run(out):
    if not __debug__ or os.environ.get("OPENMM_PLUGIN_DIR"):
        raise RuntimeError("stock OpenMM and enabled checks required")
    out.mkdir(parents=True)
    sources = ["PROTOCOL.md", "protocol.sha256", "generate.py", "run.py", "input/4AKE.pdb"]
    # The reference is only read by the scoring script.
    checks = {p: digest(HERE / p) for p in sources}
    for line in (HERE / "protocol.sha256").read_text().splitlines():
        h, p = line.split("  ")
        if p in checks:
            assert checks[p] == h
    dump(out / "freeze.json", checks)
    wall = {}
    for part in PARTS:
        t = perf_counter()
        subprocess.run(
            [sys.executable, "-B", str(HERE / "run.py"), "--part", part, "--out", str(out)],
            check=True,
        )
        wall[part] = perf_counter() - t
        print(part, wall[part], flush=True)
    files = {p.name: digest(p) for p in out.iterdir() if p.is_file()}
    dump(out / "wall.json", dict(elapsed=wall, files=files))


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--out", type=Path, default=OUT)
    p.add_argument("--part", choices=PARTS)
    a = p.parse_args()
    if a.part == "prepare":
        prepare(a.out)
    elif a.part:
        worker(a.out, a.part)
    else:
        run(a.out)
