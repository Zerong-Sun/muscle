"""Replay pair lists with CPU Reference trajectories. No OpenCL context is created."""

import argparse
import csv
from hashlib import sha256
import json
import os
from pathlib import Path
import platform
import subprocess
import tempfile
from time import perf_counter

for variable in ("OPENMM_CPU_THREADS", "VECLIB_MAXIMUM_THREADS", "OMP_NUM_THREADS",
                 "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[variable] = "1"

import numpy as np
import openmm as mm
from openmm import app, unit


HERE = Path(__file__).resolve().parent
MD = HERE.parents[4]
DATA = MD / "data/v1"
GPU = MD / "gpu/diagnosis/results"
ARCHIVE = HERE / "results/2026-12-29/E1/N01"
ARMS = ("v13", "mean2", "mean2.25", "mean1.25")
SEEDS = (202, 303, 404)
CUTS = (1.0, 0.7)
# The original seed-101 regression targets are fixed here to keep this
# independent of the untracked experimental replay and its generated files.
REGRESSION = {
    (1.0, "v13"): (22318421, 29155618, 0),
    (1.0, "mean2"): (22318421, 26805678, 124033),
    (0.7, "v13"): (9794444, 13535044, 0),
    (0.7, "mean2"): (9794444, 12227515, 124033),
}
FIELDS = ("step arm hits base overflow_atoms extra unguarded_misses misses "
          "oracle_s build_s main_s extra_s").split()


def topology(case):
    """Use nonbonded parameters and exceptions directly from the force field."""
    if case == "villin":
        gro = app.GromacsGroFile(str(DATA / "warm.gro"))
        vectors = gro.getPeriodicBoxVectors()
        top = app.GromacsTopFile(str(DATA / "topol.top"), periodicBoxVectors=vectors,
                                 includeDir=os.getenv("GMX_INC", "/opt/homebrew/share/gromacs/top"))
        create, grid, pos = top.createSystem, (42, 40, 36), gro.positions
    else:
        pdb = app.PDBFile(str(Path(app.__file__).parent / "data/tip3p.pdb"))
        ff = app.ForceField("tip3p.xml")
        grid, pos = (28, 32, 27), pdb.positions

        def create(**options):
            return ff.createSystem(pdb.topology, **options)

    system = create(nonbondedMethod=app.PME, nonbondedCutoff=1*unit.nanometer,
                    constraints=app.HBonds, rigidWater=True, removeCMMotion=True,
                    ewaldErrorTolerance=1e-5)
    types = (mm.NonbondedForce, mm.CMMotionRemover)
    nb, cm = ([f for f in system.getForces() if isinstance(f, typ)][0] for typ in types)
    nb.setPMEParameters(3.12341327434, *grid)
    cm.setFrequency(100)
    n = system.getNumParticles()
    params = [nb.getParticleParameters(i) for i in range(n)]
    pure = np.array([p[2]._value == 0 for p in params])
    light = np.array([system.getParticleMass(i)._value < 2 for i in range(n)])
    exc = np.array([sorted(nb.getExceptionParameters(i)[:2]) for i in range(nb.getNumExceptions())])
    assert all(p[0]._value != 0 for p in params) and not np.any(pure & ~light)
    assert (n, len(exc), pure.sum(), light.sum()) == (
        (8867, 11469, 5525, 5815) if case == "villin" else (2685, 2685, 1790, 1790))
    vectors = np.array([v._value for v in system.getDefaultPeriodicBoxVectors()])
    box = np.diag(vectors)
    assert np.array_equal(np.diag(box), vectors) and min(box) > 2
    return system, pos, box, pure, light, exc


def frames(case, seed, system, pos, box):
    if seed == 101:
        with np.load(GPU/"v1/window.npz") as a, np.load(GPU/"v2/motion.npz") as b:
            assert np.array_equal(np.r_[a["step"], b["step"]], np.arange(13))
            assert np.array_equal(a["box"], b["box"])
            return np.concatenate((a["xyz"], b["posq"][:, :, :3])).astype(float), b["box"].astype(float)
    integ = mm.VerletIntegrator(.002)
    integ.setConstraintTolerance(1e-6)
    ctx = mm.Context(system, integ, mm.Platform.getPlatformByName("Reference"))
    if case == "villin":
        origin = "v2" if seed == 202 else "v9"
        with np.load(GPU/origin/f"initial_{seed}.npz") as z:
            ctx.setPositions(z["x"])
            ctx.setVelocities(z["v"])
    else:
        ctx.setPositions(pos)
        ctx.applyConstraints(1e-6)
        ctx.setVelocitiesToTemperature(300*unit.kelvin, seed)
        ctx.applyVelocityConstraints(1e-6)
    integ.step(20)
    coords = []
    for i in range(13):
        if i:
            integ.step(1)
        coords.append(ctx.getState(positions=True).getPositions(asNumpy=True)._value)
    return np.asarray(coords), box


def bounds(x, prev, box, pure, light):
    dx = x-prev
    dx -= box*np.rint(dx/box)
    old = 2*dx
    old[np.linalg.norm(old, axis=1) > .034] = 0
    b = np.where(pure, .014, np.where(light, .019, .004))
    speed = 1.15*np.linalg.norm(3*dx, axis=1)
    for value in np.unique(b):
        speed[b == value] = np.mean(speed[b == value])
    return [(x+old, np.where(light, .060, .019))] + [
        (x+3*dx, speed + factor*b) for factor in (2., 2.25, 1.25)]


def replay(exe, case, seed, q, x, box, pure, light, exc):
    n = len(pure)
    assert x.shape == (13, n, 3) and np.isfinite(x).all()
    data = [np.asarray((n, len(ARMS), len(exc)), dtype=np.int32), box,
            np.asarray(q), pure.astype(np.uint8), exc.astype(np.int32)]
    for step in range(1, 13):
        data.append(x[step])
        if step in (1, 6):
            rules = bounds(x[step], x[step-1], box, pure, light)
            for offset in range(len(ARMS)):
                data.extend(rules[(offset + step-1) % len(ARMS)])
    result = subprocess.run([exe], input=b"".join(a.tobytes() for a in data),
                            stdout=subprocess.PIPE, check=True)
    rows = []
    for line in csv.DictReader(result.stdout.decode().splitlines(), fieldnames=FIELDS):
        row = {key: float(v) if key.endswith("_s") else int(v) for key, v in line.items()}
        row["arm"] = ARMS[row["arm"]]
        assert not row["misses"]
        rows.append(dict(case=case, seed=seed, q_nm=q, **row))
    assert len(rows) == 12*len(ARMS)
    return rows


def summarize(rows):
    summary = []
    for case, seed, q in dict.fromkeys((r["case"], r["seed"], r["q_nm"]) for r in rows):
        batch = [r for r in rows if (r["case"], r["seed"], r["q_nm"]) == (case, seed, q)]
        for arm in ARMS:
            trials = [r for r in batch if r["arm"] == arm]
            assert {r["step"] for r in trials} == set(range(1, 13)) and len(trials) == 12
            counts = {k: sum(r[k] for r in trials) for k in FIELDS[2:-4]}
            total = counts["base"] + counts["extra"]
            if arm == "v13":
                baseline = total
            if seed == 101 and (q, arm) in REGRESSION:
                assert (counts["hits"], counts["base"], counts["extra"]) == REGRESSION[q, arm]
            summary.append(dict(case=case, seed=seed, q_nm=q, arm=arm, **counts, total=total,
                                saving_pct=round(100*(1-total/baseline), 4)))
    assert len(summary) == 7*len(CUTS)*len(ARMS)
    assert sum(r["unguarded_misses"] for r in summary if r["arm"] == "mean1.25") > 0
    return summary


def write(path, rows):
    with path.open("x", newline="") as f:
        out = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        out.writeheader()
        out.writerows(rows)


def run(out, tmp):
    started = perf_counter()
    exe = tmp/"audit"
    subprocess.run(["c++", "-std=c++17", "-O3", "-ffp-contract=off", str(HERE/"audit.cpp"),
                    "-o", exe], check=True)
    rows, inputs, costs = [], [], []
    for case in ("villin", "water"):
        t = perf_counter()
        system, pos, box, pure, light, exc = topology(case)
        system_hash = sha256(mm.XmlSerializer.serialize(system).encode()).hexdigest()
        setup_s = perf_counter()-t
        for seed in ((101, *SEEDS) if case == "villin" else SEEDS):
            print(case, seed, flush=True)
            t = perf_counter()
            x, lengths = frames(case, seed, system, pos, box)
            coord_s = perf_counter()-t
            inputs.append(dict(case=case, seed=seed, n=len(pure), exclusions=len(exc),
                               box_nm=" ".join(map(str, lengths)), system_sha256=system_hash,
                               xyz_sha256=sha256(x.tobytes()).hexdigest()))
            for q in CUTS:
                t = perf_counter()
                batch = replay(exe, case, seed, q, x, lengths, pure, light, exc)
                rows.extend(batch)
                costs.append(dict(case=case, seed=seed, q_nm=q, setup_s=setup_s,
                                  coordinates_s=coord_s, replay_s=perf_counter()-t,
                                  oracle_s=sum(r["oracle_s"] for r in batch if r["arm"] == "v13")))
                setup_s = coord_s = 0.0
    summary = summarize(rows)
    out.mkdir(parents=True, exist_ok=False)
    for name, table in (("steps", rows), ("summary", summary), ("inputs", inputs), ("costs", costs)):
        write(out/(name+".csv"), table)
    meta = dict(python=platform.python_version(), numpy=np.__version__, openmm=mm.__version__,
                revision=mm.version.git_revision, platform=platform.platform(),
                compiler=subprocess.check_output(["c++", "--version"], text=True).splitlines()[0],
                wall_s=perf_counter()-started, source_sha256={
                    p.name: sha256(p.read_bytes()).hexdigest() for p in (HERE/"audit.cpp", HERE/"audit.py")})
    (out/"run.json").write_text(json.dumps(meta, indent=2)+"\n")


def main():
    if not __debug__:
        raise RuntimeError("assertions must be enabled")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, help="write new run to an unused path, otherwise verify archive")
    args = p.parse_args()
    if args.out and args.out.exists():
        p.error("destination exists")
    with tempfile.TemporaryDirectory() as work:
        tmp = Path(work)
        out = args.out or tmp/"result"
        run(out, tmp)
        if not args.out:
            for file in ("inputs.csv", "summary.csv", "steps.csv"):
                def deterministic(path):
                    with path.open() as f:
                        return [{k: v for k,v in r.items() if not k.endswith("_s")} for r in csv.DictReader(f)]
                assert deterministic(out/file) == deterministic(ARCHIVE/file), file
            print("Verified 672 per-step rows, 56 summaries and 7 input digests.")


if __name__ == "__main__":
    main()
