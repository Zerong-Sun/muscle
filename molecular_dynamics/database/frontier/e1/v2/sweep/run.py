"""K02 OpenCL factorial study. Use a separate interpreter for each job."""

import argparse
import json
import os
import random
import subprocess
import sys
from hashlib import sha256
from itertools import product
from pathlib import Path
from threading import Event, Thread
from time import perf_counter as now

HERE = Path(__file__).resolve().parent
V1 = HERE.parents[1] / "v1"
MD = HERE.parents[4]
BASE = MD / "gpu/diagnosis/results"
DATA = MD / "data/v1"
sys.path.insert(0, str(V1))
from campaign import digest, observe, stamp  # noqa: E402

OPENMM = "b399af4725573963b46d6c1083fdcf7a37615857"
SCHEDULE = {"tune": [53101, 53102, 53103, 53104], "confirm": [53201, 53202, 53203, 53204]}
GRID = [42, 40, 36]
ARMS = {
    "stock": dict(plugin=None, grid=GRID, cutoff_nm=1.0, bounds="native", bits=None),
    "v16": dict(plugin="tileplugin", grid=GRID, cutoff_nm=1.0, bounds="motion", bits=32),
    "q90": dict(plugin="q90", grid=[54, 50, 45], cutoff_nm=0.9, bounds="normal", bits=None),
}
for z, r, b, p in product((24, 26), (675, 700), ("normal", "mid"), (28, 32)):
    name = f"z{z}_r{r}"
    ARMS[f"{name}_{b}_p{p}"] = dict(
        plugin=name, grid=[32, 30, z], cutoff_nm=r / 1000, bounds=b, bits=p
    )
FIXED = dict(
    WG="128",
    NARROW="1",
    EW="fp7",
    SKIN="0.14",
    CENTER="1",
    MOTION="1",
    LOCAL_RANK="1",
    MD_TORQUE="1",
    MD_REG="1",
    MD_JOIN="1",
    MD_BOND="1",
    MD_CARRY="1",
    MD_CM="100",
    MD_SYNC="1",
    MD_POLISH_TIGHT="1",
    V13_ORDER="split",
)
V16 = dict(V14_ORDER="5", V14_FAST="1", V14_PERIOD="32", V16_LAYOUT="2,7,8,9,0,256")
STEPS = 500
STRIDE = 250


def dump(path, obj):
    with path.open("x") as f:
        json.dump(obj, f, ensure_ascii=False, indent=2, allow_nan=False)
        f.write("\n")


def settings(arm, build):
    row = ARMS[arm]
    if arm == "stock":
        return {}
    folder = build / row["plugin"]
    env = dict(FIXED, OPENMM_PLUGIN_DIR=str(folder))
    if arm == "q90":
        env.update(EW="q90_1", V13_TAG="1", V13_BOUNDS="normal")
    else:
        env.update(V16)
        if arm != "v16":
            env.update(BCC_GREEN=str(folder / "green.bin"), V13_BOUNDS=row["bounds"], G2_WG="64")
            if row["bits"] == 28:
                env["BCC_SINGLE_WORD"] = "1"
    return env


def context(arm):
    import openmm as mm
    from openmm import app, unit

    assert mm.__version__ == "8.6.1" and mm.version.git_revision == OPENMM
    g = app.GromacsGroFile(str(DATA / "warm.gro"))
    top = app.GromacsTopFile(
        str(DATA / "topol.top"),
        periodicBoxVectors=g.getPeriodicBoxVectors(),
        includeDir=os.environ["GMX_INC"],
    )
    system = top.createSystem(
        nonbondedMethod=app.PME,
        nonbondedCutoff=1 * unit.nanometer,
        constraints=app.HBonds,
        rigidWater=True,
        removeCMMotion=True,
        ewaldErrorTolerance=1e-5,
    )
    assert system.getNumParticles() == 8867 and system.getNumConstraints() == 8576
    for f in system.getForces():
        if isinstance(f, mm.NonbondedForce):
            nb = f
            nb.setPMEParameters(
                3.2 / 0.9 if arm == "q90" else 3.12341327434,
                *(ARMS[arm]["grid"] if arm == "q90" else GRID),
            )
        if isinstance(f, mm.CMMotionRemover):
            f.setFrequency(100)
    integ = mm.VerletIntegrator(0.002)
    integ.setConstraintTolerance(1e-6)
    lib = "libOpenMMOpenCL.dylib"
    libs = [Path(x).resolve() for x in mm.pluginLoadedLibNames if Path(x).name == lib]
    assert len(libs) == 1
    if arm == "stock":
        assert libs[0].parent.name == "plugins" and "OPENMM_PLUGIN_DIR" not in os.environ
    else:
        assert libs[0] == (Path(os.environ["OPENMM_PLUGIN_DIR"]) / lib).resolve()
    platform = mm.Platform.getPlatformByName("OpenCL")
    ctx = mm.Context(
        system, integ, platform, {"Precision": "single", "DeviceIndex": "0", "UseCpuPme": "false"}
    )
    props = {k: platform.getPropertyValue(ctx, k) for k in platform.getPropertyNames()}
    assert props["DeviceName"] == "Apple M2 Pro" and props["Precision"] == "single"
    assert props["UseCpuPme"] == "false" and props["DeviceIndex"] == "0"
    assert list(nb.getPMEParametersInContext(ctx)[1:]) == ARMS[arm]["grid"]
    ctx.setPositions(g.positions)
    ctx.applyConstraints(1e-6)
    return ctx, integ, props


def frames(ctx, phase):
    import numpy as np

    if phase == "accuracy":
        with np.load(BASE / "v16/held.npz") as h, np.load(BASE / "v16/truth.npz") as t:
            x, f, e = h["x"], t["F"], t["E"]
            seeds = np.repeat(h["seeds"], 2)
            times = np.tile(h["steps"] * 0.002, 12)
    else:
        with (
            np.load(MD / "gpu/results/v1/ns_stock_202.frames.npz") as h,
            np.load(BASE / "v13/reference.npz") as t,
        ):
            x, f, e = h["x"][1::2], t["tight_F"][9:], t["tight_E"][9:]
            seeds, times = [202] * 10, range(50, 1000, 100)
    assert x.shape == f.shape == (len(times), 8867, 3)
    samples = []
    for i, pos in enumerate(x):
        ctx.setPositions(pos)
        st = ctx.getState(forces=True, energy=True)
        force = st.getForces(asNumpy=True)._value
        err = force - f[i]
        assert np.isfinite(err).all()
        samples.append(
            dict(
                seed=int(seeds[i]),
                ps=float(times[i]),
                norm_df=np.linalg.norm(err),
                norm_ref=np.linalg.norm(f[i]),
                peak_df=np.max(abs(err)),
                dE=float(st.getPotentialEnergy()._value - e[i]),
                F_sha=sha256(force.tobytes()).hexdigest(),
            )
        )
    return dict(frames=samples)


def integrate(ctx, it, seed, dest):
    import numpy as np

    t = now()
    s = ctx.getSystem()
    a, b, r = zip(
        *(s.getConstraintParameters(i) for i in range(s.getNumConstraints())), strict=True
    )
    a, b, r = np.array(a), np.array(b), np.array([d._value for d in r])
    ctx.setVelocitiesToTemperature(300, seed)
    ctx.applyVelocityConstraints(1e-6)
    prepare = now() - t
    output, series = [], []
    step = sync = check = 0.0
    for n in range(0, STEPS + 1, STRIDE):
        if n:
            t = now()
            it.step(STRIDE)
            step += now() - t
        t = now()
        state = ctx.getState(positions=True, energy=True)
        xyz = state.getPositions(asNumpy=True)._value.copy()
        e, k = state.getPotentialEnergy()._value, state.getKineticEnergy()._value
        sync += now() - t
        t = now()
        peak = np.max(abs(np.linalg.norm(xyz[a] - xyz[b], axis=1) - r))
        assert (
            state.getStepCount() == n
            and peak <= 1e-5
            and np.isfinite(xyz).all()
            and np.isfinite(e + k)
        )
        output.append(xyz)
        series.append(dict(step=n, potential=e, kinetic=k, max_error_nm=peak))
        check += now() - t
    t = now()
    with (dest / "xyz.npy").open("xb") as f:
        np.save(f, np.stack(output), allow_pickle=False)
        f.flush()
        os.fsync(f.fileno())
    return dict(
        seed=seed,
        series=series,
        prepare_s=prepare,
        step_s=step,
        sync_read_s=sync,
        check_s=check,
        write_s=now() - t,
        xyz_sha=digest(dest / "xyz.npy"),
    )


def worker(dest, phase, arm, seed):
    import numpy  # noqa: F401
    import openmm  # noqa: F401

    t = now()
    ctx, it, props = context(arm)
    setup = now() - t
    values = (
        frames(ctx, phase) if phase in ("accuracy", "holdout") else integrate(ctx, it, seed, dest)
    )
    dump(dest / "record.json", dict(phase=phase, arm=arm, setup_s=setup, props=props, **values))


def schedule(phase, winner=None):
    if phase in ("accuracy", "holdout"):
        arms = (
            list(ARMS)
            if phase == "accuracy"
            else list(dict.fromkeys(["v16", "stock", "q90", winner]))
        )
        return [dict(phase=phase, arm=arm, seed=0, slot=i) for i, arm in enumerate(arms)]
    arms = list(ARMS) if phase == "tune" else ["v16", winner]
    jobs = []
    for i, seed in enumerate(SCHEDULE[phase]):
        if i % 2 == 0:
            order = arms.copy()
            random.Random(seed + 1103).shuffle(order)
        else:
            order.reverse()
        jobs.extend(dict(phase=phase, arm=a, seed=seed, slot=j) for j, a in enumerate(order))
    return jobs


def signatures(build):
    files = [HERE / f for f in ("build.sh", "run.py", "report.py")] + [
        V1 / "campaign.py",
        V1 / "thermal.m",
    ]
    files.extend(
        DATA / f for f in ("warm.gro", "topol.top", "topol_Protein.itp", "topol_Other2.itp")
    )
    files.extend(
        [
            BASE / "v16/held.npz",
            BASE / "v16/truth.npz",
            BASE / "v13/reference.npz",
            MD / "gpu/results/v1/ns_stock_202.frames.npz",
        ]
    )
    manifest = {p.relative_to(MD).as_posix(): digest(p) for p in files}
    plugins = {}
    for line in (build / "build.sha256").read_text().splitlines():
        h, name = line.split("  ")
        assert digest(build / name) == h
        plugins[name] = h
    return dict(
        sources=manifest,
        plugins=plugins,
        openmm=OPENMM,
        arms=ARMS,
        steps=STEPS,
        stride=STRIDE,
        seeds=SCHEDULE,
        fixed=FIXED,
        v16=V16,
        python=sys.version.split()[0],
    )


def launch(out, build, jobs):
    stage = out / jobs[0]["phase"]
    stage.mkdir()
    dump(stage / "jobs.json", jobs)
    with (stage / "ledger.jsonl").open("x") as ledger:
        for index, row in enumerate(jobs):
            dest = stage / f"{index:03d}"
            dest.mkdir()
            arm = row["arm"]
            env = {
                k: os.environ[k]
                for k in ("HOME", "USER", "LANG", "TMPDIR", "PATH")
                if k in os.environ
            }
            env.update(
                GMX_INC=os.getenv("GMX_INC", "/opt/homebrew/share/gromacs/top"),
                OMP_NUM_THREADS="1",
                OPENBLAS_NUM_THREADS="1",
                VECLIB_MAXIMUM_THREADS="1",
                **settings(arm, build),
            )
            cmd = [
                sys.executable,
                "-B",
                str(HERE / "run.py"),
                "worker",
                str(dest),
                row["phase"],
                arm,
                str(row["seed"]),
            ]
            with (dest / "log.txt").open("x") as log:
                start = stamp()
                t = now()
                ret = subprocess.run(cmd, cwd=dest, env=env, stdout=log, stderr=log)
                wall = now() - t
            record = dict(
                **row, index=index, start=start, end=stamp(), wall_s=wall, rc=ret.returncode
            )
            print(json.dumps(record), file=ledger, flush=True)
            print(index, record["phase"], arm, row["seed"], round(wall, 3), flush=True)
            ret.check_returncode()
            text = (dest / "log.txt").read_text()
            if arm == "v16":
                assert "V16 2,7,8,9,0,256 0" in text and "V14 5 42 40 36" in text
            elif arm.startswith("z"):
                assert (
                    "BCC rect "
                    + " ".join(map(str, ARMS[arm]["grid"]))
                    + " "
                    + str(ARMS[arm]["cutoff_nm"])
                    + " "
                    in text
                ), text


def main(args):
    import report

    path = args.out.resolve()
    build = args.build.resolve()
    plan = signatures(build)
    if args.phase == "accuracy":
        path.mkdir(parents=True)
        dump(path / "setup.json", plan)
    else:
        assert plan == json.loads((path / "setup.json").read_text())
    stop, ready = Event(), Event()
    monitor = Thread(
        target=observe,
        args=(path / (args.phase + "_load.jsonl"), args.thermal.resolve(), stop, ready),
        daemon=True,
    )
    monitor.start()
    try:
        assert ready.wait(10)
        if args.phase == "accuracy":
            launch(path, build, schedule("accuracy"))
            report.screen(path)
        else:
            launch(path, build, schedule("tune"))
            winner = report.select(path)
            dump(path / "selection.json", dict(winner=winner, selected_at=stamp()))
            launch(path, build, schedule("confirm", winner))
            launch(path, build, schedule("holdout", winner))
    finally:
        stop.set()
        monitor.join()
    if args.phase == "timed":
        report.summarize(path)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without Python optimization")
    if sys.argv[1] == "worker":
        worker(Path(sys.argv[2]), sys.argv[3], sys.argv[4], int(sys.argv[5]))
    else:
        cli = argparse.ArgumentParser(description=__doc__)
        cli.add_argument("phase", choices=["accuracy", "timed"])
        cli.add_argument("out", type=Path)
        cli.add_argument("--thermal", type=Path, required=True)
        cli.add_argument("--build", type=Path, required=True)
        main(cli.parse_args())
