"""One cold process or one same-topology batch. No access to the reference ensemble."""

from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import json
import os
from pathlib import Path
import sys
from time import perf_counter as clock

import numpy as np
import openmm as mm
from openmm import app

HERE = Path(__file__).resolve().parent
MD = HERE.parents[3]
PLAN = json.loads((HERE / "protocol.json").read_text())


def load_domain(data, name):
    lines = [
        l
        for l in (data / (name + ".pdb")).read_text().splitlines()
        if l.startswith(("ATOM", "HETATM"))
    ]
    x = np.array([[float(l[j : j + 8]) for j in (30, 38, 46)] for l in lines]) / 10
    top = app.Topology()
    c = top.addChain()
    atoms = []
    prev = None
    assert lines[0][12:16].strip() == "CAY" and lines[-6][12:16].strip() == "NT"
    for i, l in enumerate(lines):
        key = l[22:26]
        residue = l[17:21].strip()
        if i < 6:
            key, residue = "ace", "ACE"
        if i >= len(lines) - 6:
            key, residue = "nme", "NME"
        if key != prev:
            r = top.addResidue(residue, c)
        a = top.addAtom(l[12:16].strip(), app.element.get_by_symbol(l[76:78].strip()), r)
        prev = key
        atoms.append(a)
    for i, j in np.loadtxt(data / (name + ".bonds"), dtype=int):
        top.addBond(atoms[i], atoms[j])
    return top, x


def domain(name):
    top, x = load_domain(HERE / "inputs", name)
    assert len(x) == PLAN["domains"][name]
    ff = app.ForceField("amber14/protein.ff14SB.xml", "implicit/obc2.xml")
    system = ff.createSystem(
        top, nonbondedMethod=app.NoCutoff, constraints=app.HBonds, removeCMMotion=True
    )
    return system, x


def new_context(system, seed, cfg):
    it = mm.LangevinMiddleIntegrator(cfg["temperature_K"], cfg["friction_per_ps"][0], 0.002)
    it.setRandomNumberSeed(seed + 100000)
    it.setConstraintTolerance(1e-6)
    p = mm.Platform.getPlatformByName("OpenCL")
    ctx = mm.Context(system, it, p, {"Precision": "single", "DeviceIndex": "0"})
    return ctx, it, {k: p.getPropertyValue(ctx, k) for k in p.getPropertyNames()}


def fingerprint(*arrays):
    h = sha256()
    for x in arrays:
        assert np.isfinite(x).all()
        h.update(np.ascontiguousarray(x, dtype="<f8").tobytes())
    return h.hexdigest()


def snapshot(ctx):
    st = ctx.getState(positions=True, velocities=True, forces=True, energy=True)
    x, v, f = (g(asNumpy=True)._value for g in (st.getPositions, st.getVelocities, st.getForces))
    return dict(
        x=fingerprint(x),
        v=fingerprint(v),
        f=fingerprint(f),
        u=st.getPotentialEnergy()._value,
        k=st.getKineticEnergy()._value,
    )


def save(path, xyz):
    t = clock()
    small = xyz.astype("<f4")
    with path.open("xb") as fp:
        np.savez_compressed(fp, xyz=small if np.array_equal(small, xyz) else xyz)
        fp.flush()
        os.fsync(fp.fileno())
    return clock() - t


def simulate(ctx, it, seed, cfg, implicit, bonds, dof):
    t = clock()
    assert ctx.getStepCount() == 0 and ctx.getTime()._value == 0
    ctx.setVelocitiesToTemperature(cfg.get("temperature_K", cfg.get("velocity_K")), seed)
    ctx.applyVelocityConstraints(1e-6)
    start = snapshot(ctx)
    initialize = clock() - t
    t = clock()
    it.step(cfg["thermal_steps"])
    warm = snapshot(ctx)
    if implicit:
        it.setFriction(cfg["friction_per_ps"][1])
    thermal = clock() - t
    xyz, energies, step, read, check = [], [], 0.0, 0.0, 0.0
    i, j, r = bonds
    for n in range(0, cfg["production_steps"], cfg["stride"]):
        t = clock()
        it.step(cfg["stride"])
        step += clock() - t
        t = clock()
        st = ctx.getState(positions=True, energy=True)
        x = st.getPositions(asNumpy=True)._value.copy()
        u, k = st.getPotentialEnergy()._value, st.getKineticEnergy()._value
        read += clock() - t
        t = clock()
        assert st.getStepCount() == n + cfg["stride"] + cfg["thermal_steps"]
        err = float(np.abs(np.linalg.norm(x[i] - x[j], axis=1) - r).max())
        assert np.isfinite(x).all() and np.isfinite(u + k) and err <= PLAN["max_constraint_nm"], err
        xyz.append(x)
        energies.append([u, k, err])
        check += clock() - t
    xyz = np.asarray(xyz)
    return xyz, dict(
        seed=seed,
        rng=seed + 100000 if implicit else None,
        dof=dof,
        start=start,
        warm=warm,
        init_s=initialize,
        thermal_s=thermal,
        step_call_s=step,
        sync_read_s=read,
        check_s=check,
        observations=energies,
        xyz_sha=fingerprint(xyz),
    )


def run(path, name, mode, seeds):
    assert mm.__version__ == PLAN["openmm"] and len(set(seeds)) == len(seeds)
    implicit = name != "villin"
    cfg = PLAN["S01" if implicit else "S02"]
    t = clock()
    if implicit:
        assert "OPENMM_PLUGIN_DIR" not in os.environ
        system, x = domain(name)
        ctx, it, props = new_context(system, seeds[0], cfg)
        ctx.setPositions(x)
        ctx.applyConstraints(1e-6)
    else:
        sys.path.insert(0, str(MD / "gpu/src"))
        from run import context

        os.chdir(MD / "data/v1")
        ctx, it, props = context()
        system = ctx.getSystem()
    assert props["DeviceName"] == PLAN["device"] and props["Precision"] == PLAN["precision"]
    assert props["UseCpuPme"] == "false"
    setup = clock() - t
    t = clock()
    if implicit:
        mm.LocalEnergyMinimizer.minimize(ctx, 50.0, 30)
        ctx.applyConstraints(1e-6)
        base = ctx.getState(positions=True).getPositions(asNumpy=True)._value.copy()
        ctx.setPositions(base)
    elif mode != "cold":
        checkpoint = ctx.createCheckpoint()
    prepare = clock() - t
    i, j, r = zip(*(system.getConstraintParameters(a) for a in range(system.getNumConstraints())))
    bonds = np.array(i), np.array(j), np.array([d._value for d in r])
    dof = 3 * system.getNumParticles() - len(i) - 3
    np.savez(path / "constraints.npz", i=bonds[0], j=bonds[1], r=bonds[2])
    records, pending = [], []
    with ThreadPoolExecutor(1) as writer:
        for index, seed in enumerate(seeds):
            t = clock()
            if index and implicit:
                # New stochastic Context, never continue another replica's random stream.
                del ctx, it
                ctx, it, _ = new_context(system, seed, cfg)
                ctx.setPositions(base)
            elif index:
                ctx.loadCheckpoint(checkpoint)
            reset = clock() - t
            xyz, row = simulate(ctx, it, seed, cfg, implicit, bonds, dof)
            row["reset_s"] = reset
            dest = path / f"{seed}.npz"
            if mode == "cold":
                row["write_s"] = save(dest, xyz)
            else:
                pending.append(writer.submit(save, dest, xyz))
            records.append(row)
        t = clock()
        for row, future in zip(records, pending):
            row["write_s"] = future.result()
        drain = clock() - t
    metadata = dict(
        domain=name,
        mode=mode,
        n=system.getNumParticles(),
        engine=mm.__version__,
        platform=props,
        build=mm.version.git_revision,
        setup_s=setup,
        prepare_s=prepare,
        drain_s=drain,
        replicas=records,
    )
    (path / "meta.json").write_text(json.dumps(metadata, allow_nan=False, indent=2) + "\n")


if __name__ == "__main__":
    run(Path(sys.argv[1]).resolve(), sys.argv[2], sys.argv[3], list(map(int, sys.argv[4:])))
