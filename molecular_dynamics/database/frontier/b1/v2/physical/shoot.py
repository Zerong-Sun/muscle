"""Short re-solvated independent launches on CPU. No field here is a transition time."""

import argparse
import hashlib
import json
import random
import sys
import time
from datetime import datetime
from pathlib import Path

import numpy as np
import openmm as mm
from openmm import app, unit

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2] / "internal"))
from system_md import load_domain  # noqa:E402


def sha(f):
    return hashlib.sha256(f.read_bytes()).hexdigest()


def shot(row, arm, xyz, ff, p):
    seed = row["seed"] + arm
    random.seed(seed)
    rot, _ = np.linalg.qr(np.random.default_rng(seed).normal(size=(3, 3)))
    rot[:, 0] *= np.linalg.det(rot)
    x = (xyz - xyz.mean(0)) @ rot
    top, _ = load_domain(HERE.parents[2] / "internal/data", p["domain"])
    if len(x) != top.getNumAtoms():
        raise ValueError("topology mismatch")
    m = app.Modeller(top, x * unit.nanometer)
    m.addSolvent(ff, model="tip3p", padding=p["padding_nm"] * unit.nanometer, neutralize=True)
    system = ff.createSystem(
        m.topology,
        nonbondedMethod=app.PME,
        nonbondedCutoff=0.9 * unit.nanometer,
        constraints=app.HBonds,
        rigidWater=True,
        removeCMMotion=True,
    )
    it = mm.LangevinMiddleIntegrator(row["temp"], 1.0, p["dt_fs"] * 0.001)
    it.setRandomNumberSeed(seed)
    it.setConstraintTolerance(1.0e-6)
    platform = mm.Platform.getPlatformByName("CPU")
    ctx = mm.Context(system, it, platform, {"Threads": "2", "DeterministicForces": "true"})
    ctx.setPositions(m.positions)
    ctx.applyConstraints(1.0e-6)
    mm.LocalEnergyMinimizer.minimize(ctx, 50.0, 50)
    ctx.setVelocitiesToTemperature(row["temp"] * unit.kelvin, seed + 50000)
    coords, water, box, energies = [], [], [], []
    oxygen = np.array(
        [a.index for a in m.topology.atoms() if a.residue.name == "HOH" and a.element.symbol == "O"]
    )
    steps = [-p["settle_steps"]] + list(range(0, p["observe_steps"] + 1, p["sample_steps"]))
    for k, step in enumerate(steps):
        if k:
            it.step(step - steps[k - 1])
        s = ctx.getState(getPositions=True, getEnergy=True)
        y = s.getPositions(asNumpy=True).value_in_unit(unit.nanometer)
        e = s.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
        if not np.isfinite(y).all() or not np.isfinite(e):
            raise ValueError("nonfinite trajectory")
        energies.append(e)
        coords.append(y[: len(x)].astype(np.float32))
        if step in (0, p["observe_steps"]):
            water.append(y[oxygen].astype(np.float32))
            box.append(s.getPeriodicBoxVectors(asNumpy=True).value_in_unit(unit.nanometer))
    return dict(
        protein_nm=np.array(coords),
        water_o_nm=np.array(water),
        box_nm=np.array(box),
        steps=np.array(steps),
        energy_kj_mol=np.array(energies),
        atoms=system.getNumParticles(),
    )


def launch(dest, start, stop):
    p = json.loads((HERE / "plan.json").read_text())
    meta = json.loads((HERE / "inputs/starts.json").read_text())
    file = HERE / "inputs/starts.npz"
    if meta["sha256"] != sha(file) or meta["plan"] != sha(HERE / "plan.json"):
        raise ValueError("unfrozen input")
    with np.load(file) as z:
        xyz = z["xyz_angstrom"].astype(float) / 10
    t, c = time.perf_counter(), time.process_time()
    ff = app.ForceField("amber14/protein.ff14SB.xml", "amber14/tip3p.xml")
    dest.mkdir(exist_ok=True, parents=True)
    for index in range(start, stop):
        row = meta["cases"][index // 2]
        arm = index % 2
        out = dest / f"arm{index:02d}.npz"
        log = out.with_suffix(".json")
        if out.exists() or log.exists():
            raise FileExistsError(out)
        record = dict(
            **row,
            arm=arm,
            random_seed=row["seed"] + arm,
            platform="CPU",
            threads=2,
            start_time=datetime.now().astimezone().isoformat(),
            openmm=mm.__version__,
            input=meta["sha256"],
            code=sha(Path(__file__)),
            plan=meta["plan"],
            gpu_hours=0,
        )
        try:
            data = shot(row, arm, xyz[row["index"]], ff, p)
            np.savez_compressed(out, **data)
            record.update(status="ok", atoms=data["atoms"], sha256=sha(out))
        except Exception as ex:
            record.update(status="failed", error=repr(ex))
            if index == 0:
                raise
        finally:
            record.update(wall_s=time.perf_counter() - t, cpu_s=time.process_time() - c)
            log.write_text(json.dumps(record, indent=2) + "\n")
        print(
            index, record["status"], record.get("error", ""), round(record["wall_s"], 3), flush=True
        )
        t, c = time.perf_counter(), time.process_time()


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("dest", type=Path)
    cli.add_argument("start", type=int)
    cli.add_argument("stop", type=int)
    args = cli.parse_args()
    launch(args.dest, args.start, args.stop)
