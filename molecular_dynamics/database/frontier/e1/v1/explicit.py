"""Villin S04/S05. Rebuild GPU state between independent jobs, never resume a partial path."""

from concurrent.futures import ThreadPoolExecutor
import csv
import json
import os
from pathlib import Path
import subprocess
import sys
from threading import Event, Thread
from time import perf_counter as clock

from campaign import HERE, MD, PLAN, digest, environment, observe, schedule, stamp

DIAG = MD / "gpu/diagnosis/results"
LONG_PS = 50
LONG_SEEDS = (101, 202)


def jobs(stage):
    if stage == "S04":
        for row in schedule("S02"):
            if row["mode"] == "resident":
                row["mode"] = "rebuild"
            yield row
    else:
        for i, seed in enumerate(LONG_SEEDS, 1):
            yield dict(block=i, domain="villin", mode="trace", engine="loop", seeds=[seed])


def trace(dest, seed, ctx, it, bonds):
    import numpy as np
    from worker import fingerprint

    with np.load(DIAG / f"v2/initial_{seed}.npz") as data:
        ctx.setPositions(data["x"])
        ctx.setVelocities(data["v"])
    ca = json.loads((MD / "gpu/results/v1/system.json").read_text())["ca"]
    a, b, d = bonds
    frames = []
    with (dest / "trace.csv").open("x") as f:
        out = csv.writer(f, lineterminator="\n")
        out.writerow(["ps", "potential", "kinetic", "max_constraint_nm", "xv_sha256"])
        for n in range(2 * LONG_PS + 1):
            if n:
                it.step(250)
            state = ctx.getState(positions=True, velocities=True, energy=True)
            x, v = [g(asNumpy=True)._value for g in (state.getPositions, state.getVelocities)]
            e, k = state.getPotentialEnergy()._value, state.getKineticEnergy()._value
            err = abs(np.linalg.norm(x[a] - x[b], axis=1) - d).max()
            assert np.isfinite(e + k) and err <= PLAN["max_constraint_nm"]
            out.writerow([n * 0.5, e, k, err, fingerprint(x, v)])
            frames.append(x[ca])
            f.flush()
    np.savez_compressed(dest / "ca.npz", xyz=frames)


def worker(dest, mode, seeds):
    import numpy as np
    from worker import mm, app, simulate, save

    sys.path.insert(0, str(MD / "gpu/src"))
    from run import context

    os.chdir(MD / "data/v1")
    t = clock()
    ctx, it, props = context()
    assert props["DeviceName"] == PLAN["device"] and props["Precision"] == "single"
    assert mm.__version__ == PLAN["openmm"] and props["UseCpuPme"] == "false"
    system = ctx.getSystem()
    i, j, r = zip(*(system.getConstraintParameters(a) for a in range(system.getNumConstraints())))
    bonds = np.array(i), np.array(j), np.array([d._value for d in r])
    dof = 3 * system.getNumParticles() - len(i) - 3
    np.savez(dest / "constraints.npz", i=bonds[0], j=bonds[1], r=bonds[2])
    setup = clock() - t
    records, pending = [], []
    if mode == "trace":
        trace(dest, seeds[0], ctx, it, bonds)
        drain = 0.0
    else:
        with ThreadPoolExecutor(1) as writer:
            for index, seed in enumerate(seeds):
                t = clock()
                if index:
                    ctx.reinitialize(preserveState=False)
                    ctx.setPositions(app.GromacsGroFile("warm.gro").positions)
                    ctx.applyConstraints(1e-6)
                reset = clock() - t
                xyz, row = simulate(ctx, it, seed, PLAN["S02"], False, bonds, dof)
                row["reset_s"] = reset
                file = dest / f"{seed}.npz"
                if mode == "cold":
                    row["write_s"] = save(file, xyz)
                else:
                    pending.append(writer.submit(save, file, xyz))
                records.append(row)
            t = clock()
            for row, future in zip(records, pending):
                row["write_s"] = future.result()
            drain = clock() - t
    meta = dict(
        domain="villin",
        mode=mode,
        n=8867,
        engine=mm.__version__,
        platform=props,
        build=mm.version.git_revision,
        setup_s=setup,
        prepare_s=0.0,
        drain_s=drain,
        replicas=records,
    )
    (dest / "meta.json").write_text(json.dumps(meta, indent=2, allow_nan=False) + "\n")


def main(stage, out, thermal, build):
    out.mkdir(parents=True)
    os.chdir(out)
    files = [
        HERE / f for f in ("worker.py", "campaign.py", "explicit.py", "protocol.json", "thermal.m")
    ]
    files += [MD / "gpu/src/run.py", MD / "gpu/results/v1/system.json"]
    files += [
        MD / "data/v1" / f
        for f in ("warm.gro", "topol.top", "topol_Protein.itp", "topol_Other2.itp")
    ]
    if stage == "S05":
        files += [DIAG / f"v2/initial_{seed}.npz" for seed in LONG_SEEDS]
    record = dict(
        stage=stage,
        start=stamp(),
        python=sys.version.split()[0],
        sources={str(p.relative_to(MD)): digest(p) for p in files},
        jobs=list(jobs(stage)),
        plugins={
            f: digest(build / f)
            for f in (
                "testg/libOpenMMOpenCL.dylib",
                "tileplugin/libOpenMMOpenCL.dylib",
                "rect/green.bin",
            )
        },
    )
    (out / "plan.json").write_text(json.dumps(record, indent=2) + "\n")
    stop, ready = Event(), Event()
    watch = Thread(target=observe, args=(out / "load.jsonl", thermal, stop, ready), daemon=True)
    watch.start()
    try:
        assert ready.wait(10)
        with (out / "process.jsonl").open("x") as ledger:
            for slot, row in enumerate(record["jobs"]):
                dest = out / f"{slot:03d}"
                dest.mkdir()
                e = environment(row["engine"], build)
                cmd = [
                    sys.executable,
                    "-B",
                    __file__,
                    "worker",
                    str(dest),
                    row["mode"],
                    *map(str, row["seeds"]),
                ]
                with (dest / "log.txt").open("x") as log:
                    start = stamp()
                    t = clock()
                    p = subprocess.run(cmd, env=e, stdout=log, stderr=log)
                    wall = clock() - t
                print(
                    json.dumps(
                        dict(slot=slot, start=start, end=stamp(), wall_s=wall, rc=p.returncode)
                    ),
                    file=ledger,
                    flush=True,
                )
                print(slot, row, round(wall, 3), flush=True)
                p.check_returncode()
                logs = (dest / "log.txt").read_text()
                if row["engine"] == "v16":
                    assert "V16 2,7,8,9,0,256 0" in logs and "V14 5 42 40 36" in logs
                if row["engine"] == "loop":
                    assert "BCC rect 32 30 24 0.7 " in logs
    finally:
        stop.set()
        watch.join()


if __name__ == "__main__":
    if sys.argv[1] == "worker":
        worker(Path(sys.argv[2]), sys.argv[3], list(map(int, sys.argv[4:])))
    else:
        assert sys.argv[1] in ("S04", "S05")
        main(sys.argv[1], *[Path(p).resolve() for p in sys.argv[2:]])
