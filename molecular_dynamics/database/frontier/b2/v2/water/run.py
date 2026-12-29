"""Explicit-water development check. Writes only a new run directory."""

import argparse
import csv
import json
import os
import platform
import random
import subprocess
import time
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime
from hashlib import sha256
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
V1 = HERE.parents[1] / "v1"
DATA = HERE.parents[2] / "internal" / "data"
BASE = V1 / "results" / "2026-12-29_B2_001"
DEFAULT = HERE / "results" / "2026-12-29_B2_water_001"
FF = ["amber14/protein.ff14SB.xml", "amber14/tip3p.xml"]
N = 500
STRIDE = 20
THREADS = 2


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def save(path, obj):
    with path.open("x") as f:
        json.dump(obj, f, indent=2, allow_nan=False)
        f.write("\n")


def timecode():
    return datetime.now().astimezone().isoformat(timespec="milliseconds")


def v17():
    args = subprocess.check_output(["ps", "-axo", "args"], text=True).splitlines()
    return sum("/v17/device17.py " in a and not a.startswith("/bin/") for a in args)


def inputs():
    with (BASE / "review.csv").open() as f:
        rows = list(csv.DictReader(f))
    assert len(rows) == len({r["placed_sha256"] for r in rows}) == 17
    cases = []
    paths = [BASE / "review.csv"]
    for domain in sorted({r["domain"] for r in rows}):
        paths.extend(
            [
                DATA / (domain + ".pdb"),
                DATA / (domain + ".bonds"),
                V1 / "inputs" / (domain + ".npz"),
            ]
        )
        cases.append(dict(domain=domain, key=domain + "_A", kind="A", source=""))
        for r in rows:
            if r["domain"] == domain:
                paths.append(BASE / r["data_path"])
                cases.append(
                    dict(
                        domain=domain,
                        key="c%03d" % int(r["index"]),
                        kind="review",
                        source=r["data_path"],
                        expected=r["placed_sha256"],
                        pairs=r["pair_ids"],
                        record_id=r["record_id"],
                    )
                )
    return cases, paths


def source(case):
    with np.load(V1 / "inputs" / (case["domain"] + ".npz")) as a:
        xyz, ca = a["x0"], a["ca"]
    if case["source"]:
        with np.load(BASE / case["source"]) as z:
            xyz = z["placed"]
        assert sha256(xyz.tobytes()).hexdigest() == case["expected"]
    return xyz, ca


def topology(domain, app):
    """Map the capped PDB and PSF bond list using the same ACE/NME split as v1."""
    lines = [
        l
        for l in (DATA / (domain + ".pdb")).read_text().splitlines()
        if l.startswith(("ATOM", "HETATM"))
    ]
    assert lines[0][12:16].strip() == "CAY" and lines[-6][12:16].strip() == "NT"
    top = app.Topology()
    chain = top.addChain()
    atoms = []
    prev = None
    for i, line in enumerate(lines):
        key, name = line[22:26], line[17:21].strip()
        if i < 6:
            key, name = "ace", "ACE"
        elif i >= len(lines) - 6:
            key, name = "nme", "NME"
        if key != prev:
            residue = top.addResidue(name, chain)
            prev = key
        atoms.append(
            top.addAtom(
                line[12:16].strip(), app.element.get_by_symbol(line[76:78].strip()), residue
            )
        )
    for i, j in np.loadtxt(DATA / (domain + ".bonds"), dtype=int):
        top.addBond(atoms[i], atoms[j])
    return top


def simulate(folder, case, row):
    import openmm as mm
    from openmm import app, unit

    begin = time.perf_counter()
    seed = row["seed"]
    random.seed(seed)
    x, ca = source(case)
    top = topology(case["domain"], app)
    assert len(x) == top.getNumAtoms()
    np.testing.assert_array_equal(ca, [a.index for a in top.atoms() if a.name == "CA"])
    # Rotate and center the solute independently against the water template.
    q, r = np.linalg.qr(np.random.default_rng(seed).normal(size=(3, 3)))
    q *= np.sign(np.diag(r))
    q[:, 0] *= np.sign(np.linalg.det(q))
    pos = (x - x.mean(0)) @ q
    ff = app.ForceField(*FF)
    model = app.Modeller(top, pos * unit.nanometer)
    model.addSolvent(
        ff, model="tip3p", padding=1.0 * unit.nanometer, boxShape="dodecahedron", neutralize=True
    )
    solv = model.positions.value_in_unit(unit.nanometer)
    initial = np.asarray(solv, float)
    np.testing.assert_allclose(pos, initial[: len(x)], atol=1e-12)
    top = model.topology
    system = ff.createSystem(
        top,
        nonbondedMethod=app.PME,
        nonbondedCutoff=0.9 * unit.nanometer,
        constraints=app.HBonds,
        rigidWater=True,
        ewaldErrorTolerance=0.0005,
    )
    restraint = mm.CustomExternalForce("0.5*k*((x-x0)^2+(y-y0)^2+(z-z0)^2)")
    restraint.addGlobalParameter("k", 1000.0)
    for name in ("x0", "y0", "z0"):
        restraint.addPerParticleParameter(name)
    for atom in list(top.atoms())[: len(x)]:
        if atom.element != app.element.hydrogen:
            restraint.addParticle(atom.index, pos[atom.index])
    system.addForce(restraint)
    it = mm.LangevinMiddleIntegrator(320.0, 1.0, 0.002)
    it.setRandomNumberSeed(seed + 1)
    it.setConstraintTolerance(1e-6)
    ctx = mm.Context(
        system,
        it,
        mm.Platform.getPlatformByName("CPU"),
        {"Threads": str(THREADS), "DeterministicForces": "true"},
    )
    ctx.setPositions(model.positions)
    ctx.applyConstraints(1e-6)
    row.update(
        atoms=len(initial),
        protein_atoms=len(x),
        water=sum(r.name == "HOH" for r in top.residues()),
        setup_s=time.perf_counter() - begin,
    )
    ts = time.perf_counter()
    mm.LocalEnergyMinimizer.minimize(ctx, 50.0, 60)
    ctx.applyConstraints(1e-6)
    ctx.setParameter("k", 0.0)
    assert ctx.getParameter("k") == 0.0
    ctx.setVelocitiesToTemperature(320.0, seed + 2)
    ctx.applyVelocityConstraints(1e-6)
    row.update(minimize_s=time.perf_counter() - ts)
    ts = time.perf_counter()
    coords, u, temp = [], [], []
    dof = 3 * len(initial) - system.getNumConstraints() - 3
    assert any(isinstance(f, mm.CMMotionRemover) for f in system.getForces())
    for step in range(0, N + 1, STRIDE):
        if step:
            it.step(STRIDE)
        state = ctx.getState(positions=True, energy=True)
        y = state.getPositions(asNumpy=True).value_in_unit(unit.nanometer)
        if not step:
            start = y.copy()
        if not np.isfinite(y).all():
            raise ValueError("Non-finite coordinate")
        coords.append(y[: len(x)].copy())
        u.append(state.getPotentialEnergy().value_in_unit(unit.kilojoules_per_mole))
        temp.append(
            2
            * state.getKineticEnergy().value_in_unit(unit.kilojoules_per_mole)
            / (0.00831446261815324 * dof)
        )
        row.update(steps=step)
    row.update(md_s=time.perf_counter() - ts)
    ts = time.perf_counter()
    if not np.isfinite([u, temp]).all():
        raise ValueError("Non-finite energy")
    atoms = list(top.atoms())
    file = folder / (row["run"] + ".npz")
    np.savez_compressed(
        file,
        hydrated=initial,
        relaxed=start,
        end=y,
        protein=np.array(coords),
        rotation=q,
        ca=ca,
        box=np.array(top.getPeriodicBoxVectors().value_in_unit(unit.nanometer)),
        atom=np.array([a.name for a in atoms]),
        residue=np.array([a.residue.name for a in atoms]),
        residue_index=np.array([a.residue.index for a in atoms]),
        bonds=np.array([[a.index, b.index] for a, b in top.bonds()]),
        step=np.arange(0, N + 1, STRIDE),
        energy_kj_mol=u,
        temperature_K=temp,
    )
    row.update(save_s=time.perf_counter() - ts, sha256=digest(file))


def work(job):
    folder, case, rep, seed = job
    begin, cpu = time.perf_counter(), time.process_time()
    row = dict(
        run=case["key"] + "_" + str(rep),
        domain=case["domain"],
        kind=case["kind"],
        key=case["key"],
        rep=rep,
        seed=seed,
        started=timecode(),
        v17_start=v17(),
        steps=0,
        error="",
    )
    try:
        simulate(folder, case, row)
    except Exception as exc:
        row["error"] = f"{type(exc).__name__}: {exc}"
    row.update(
        finished=timecode(),
        v17_end=v17(),
        wall_s=time.perf_counter() - begin,
        cpu_s=time.process_time() - cpu,
    )
    save(folder / (row["run"] + ".json"), row)
    return row


def main():
    import openmm as mm
    from openmm import app

    parser = argparse.ArgumentParser()
    parser.add_argument("out", type=Path)
    parser.add_argument("--workers", type=int, default=3)
    args = parser.parse_args()
    begin = time.perf_counter()
    cases, files = inputs()
    folder = args.out
    folder.mkdir(parents=True)
    xml = Path(app.__file__).parent / "data"
    jobs = [
        (folder, case, rep, 510000 + 10 * j + 1000 * rep)
        for rep in (1, 2)
        for j, case in enumerate(cases)
    ]
    manifest = dict(
        cases=cases,
        source={os.path.relpath(p, HERE): digest(p) for p in files},
        code=digest(HERE / "run.py"),
        python=platform.python_version(),
        numpy=np.__version__,
        openmm=mm.__version__,
        platform=platform.platform(),
        workers=args.workers,
        threads=THREADS,
        started=timecode(),
        parameters={p: digest(xml / p) for p in FF + ["tip3p.pdb"]},
        jobs=[(c["key"], r, s) for _, c, r, s in jobs],
    )
    save(folder / "plan.json", manifest)
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        for row in pool.map(work, jobs):
            print(row["run"], row["steps"], round(row["wall_s"], 3), row["error"], flush=True)
    save(folder / "clock.json", dict(wall_s=time.perf_counter() - begin, finished=timecode()))


if __name__ == "__main__":
    main()
