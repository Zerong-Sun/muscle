"""Run only the prespecified independent numerical references. No candidate search imports."""

import argparse
import hashlib
import json
import os
import platform
import sys
import time
from pathlib import Path

import numpy as np
import openmm as mm
from openmm import app, unit

HERE = Path(__file__).resolve().parent
CONFIG = json.loads((HERE / "protocol.json").read_text())
START = HERE / "public" / "start.pdb"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def stamp():
    return time.strftime("%Y-%m-%dT%H:%M:%S%z")


def simulate(out, spec, steps):
    wall = time.perf_counter()
    cpu = time.process_time()
    start = stamp()
    assert sha(START) == CONFIG["start_sha256"]
    pdb = app.PDBFile(str(START))
    n = pdb.topology.getNumAtoms()
    assert n == 582 and pdb.getNumFrames() == 1
    ff = app.ForceField(*CONFIG["force_field"])
    system = ff.createSystem(
        pdb.topology, nonbondedMethod=app.NoCutoff, constraints=app.HBonds, removeCMMotion=True
    )
    integrator = mm.LangevinMiddleIntegrator(
        320 * unit.kelvin, 1 / unit.picosecond, 2 * unit.femtoseconds
    )
    integrator.setRandomNumberSeed(spec["noise"])
    integrator.setConstraintTolerance(1e-6)
    context = mm.Context(system, integrator, mm.Platform.getPlatformByName("CPU"), {"Threads": "1"})
    context.setPositions(pdb.positions)
    context.applyConstraints(1e-6)
    context.setVelocitiesToTemperature(320 * unit.kelvin, spec["velocity"])
    stride = CONFIG["stride_steps"]
    frames = np.empty((steps // stride + 1, n, 3), dtype=np.float64)
    energies = np.empty((len(frames), 2))
    setup_s = time.perf_counter() - wall
    for i in range(len(frames)):
        if i:
            integrator.step(stride)
        state = context.getState(getPositions=True, getEnergy=True)
        frames[i] = state.getPositions(asNumpy=True).value_in_unit(unit.nanometer)
        energies[i] = [
            e.value_in_unit(unit.kilojoule_per_mole)
            for e in (state.getPotentialEnergy(), state.getKineticEnergy())
        ]
        if not (np.isfinite(frames[i]).all() and np.isfinite(energies[i]).all()):
            raise ValueError(f"nonfinite state at {i * stride} steps")
        if i and i % 100 == 0:
            print(stamp(), spec["id"], i * stride, "steps", flush=True)
    dynamics_s = time.perf_counter() - wall - setup_s
    run = dict(**spec, steps=steps, positions_nm=frames, energies_kj_mol=energies)
    identifier = f"rep{spec['id']}"
    if spec["id"]:
        with (out / f"{identifier}.npz").open("xb") as f:
            np.savez(f, **run)
    xml = mm.XmlSerializer.serialize(system)
    details = dict(
        **spec,
        start=start,
        finish=stamp(),
        pid=os.getpid(),
        python=sys.version.split()[0],
        numpy=np.__version__,
        openmm=mm.version.full_version,
        platform=platform.platform(),
        cpu_threads=context.getPlatform().getPropertyValue(context, "Threads"),
        steps=steps,
        saved=len(frames),
        ps=steps * 0.002,
        setup_s=setup_s,
        dynamics_s=dynamics_s,
        wall_s=time.perf_counter() - wall,
        cpu_s=time.process_time() - cpu,
        protocol_sha256=sha(HERE / "protocol.json"),
        simulation_sha256=sha(HERE / "simulate.py"),
        system_sha256=hashlib.sha256(xml.encode()).hexdigest(),
    )
    with (out / f"{identifier}.json").open("x") as f:
        json.dump(details, f, indent=2)
        f.write("\n")
    print(stamp(), identifier, details["dynamics_s"], "seconds", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("dest", type=Path)
    parser.add_argument("replica", type=int, choices=range(5))
    args = parser.parse_args()
    args.dest.mkdir(exist_ok=True, parents=True)
    if args.replica == 0:
        simulate(args.dest, {"id": 0, "noise": 811091, "velocity": 811093}, 1000)
    else:
        pilot = json.loads((args.dest / "rep0.json").read_text())
        assert pilot["protocol_sha256"] == sha(HERE / "protocol.json")
        assert pilot["simulation_sha256"] == sha(HERE / "simulate.py")
        steps = 100000 if pilot["dynamics_s"] <= 3.5 else 50000
        simulate(args.dest, CONFIG["replicas"][args.replica - 1], steps)
