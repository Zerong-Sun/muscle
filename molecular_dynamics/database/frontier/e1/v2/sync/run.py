"""Y01. Local OpenCL blocking-call probe. Never use these jobs to rank engines."""

import argparse
import ctypes as ct
import json
import os
import subprocess
import sys
from pathlib import Path
from threading import Event, Thread
from time import perf_counter_ns

HERE = Path(__file__).resolve().parent
V1 = HERE.parents[1] / "v1"
sys.path.insert(0, str(V1))
from campaign import MD, digest, environment, observe, stamp  # noqa: E402

INITIAL = MD / "gpu/diagnosis/results/v2/initial_101.npz"
ENGINES = ("stock", "v16", "loop")


def worker(dest, traced):
    import numpy as np

    sys.path.insert(0, str(MD / "gpu/src"))
    from run import context
    from worker import fingerprint

    os.chdir(MD / "data/v1")
    ctx, it, props = context()
    assert props["DeviceName"] == "Apple M2 Pro" and props["Precision"] == "single"
    with np.load(INITIAL) as init:
        ctx.setPositions(init["x"])
        ctx.setVelocities(init["v"])
    ctx.getState(energy=True, positions=True)
    if traced:
        probe = ct.CDLL(None)
        probe.e1_clock.restype = ct.c_uint64
        probe.e1_begin.restype = None
        probe.e1_save.argtypes = (ct.c_char_p,)
        clock = probe.e1_clock
        probe.e1_begin()
    else:
        clock = perf_counter_ns
    rows = []
    for step in range(50, 251, 50):
        begin = clock()
        it.step(50)
        after_step = clock()
        energy = ctx.getState(energy=True)
        after_energy = clock()
        positions = ctx.getState(positions=True)
        after_read = clock()
        x = positions.getPositions(asNumpy=True)._value
        assert positions.getStepCount() == step
        rows.append(
            dict(
                step=step,
                times_ns=[begin, after_step, after_energy, after_read],
                potential=energy.getPotentialEnergy()._value,
                kinetic=energy.getKineticEnergy()._value,
                x=fingerprint(x),
            )
        )
    if traced:
        rc = probe.e1_save(os.fsencode(dest / "calls.csv"))
        if rc:
            raise RuntimeError(f"Failed to record OpenCL calls: {rc}")
    meta = dict(device=props, traced=traced, rows=rows)
    (dest / "samples.json").write_text(json.dumps(meta, indent=2, allow_nan=False) + "\n")


def launch(out, build, thermal):
    out.mkdir(parents=True, exist_ok=False)
    lib = out / "e1_opencl.dylib"
    files = [
        HERE / "probe.c",
        HERE / "run.py",
        V1 / "campaign.py",
        V1 / "worker.py",
        MD / "gpu/src/run.py",
        INITIAL,
    ]
    plan = dict(
        started=stamp(),
        seed=101,
        steps=250,
        stride=50,
        dt_fs=2,
        sources={str(p.relative_to(MD)): digest(p) for p in files},
        plugins={
            p: digest(build / p)
            for p in (
                "tileplugin/libOpenMMOpenCL.dylib",
                "testg/libOpenMMOpenCL.dylib",
                "rect/green.bin",
            )
        },
    )
    subprocess.run(
        [
            "clang",
            "-std=c11",
            "-O2",
            "-Wall",
            "-Werror",
            "-Wno-deprecated-declarations",
            "-dynamiclib",
            str(HERE / "probe.c"),
            "-framework",
            "OpenCL",
            "-o",
            str(lib),
        ],
        check=True,
    )
    plan["probe_sha256"] = digest(lib)
    (out / "plan.json").write_text(json.dumps(plan, indent=2) + "\n")
    stopping, ready = Event(), Event()
    watch = Thread(target=observe, args=(out / "load.jsonl", thermal, stopping, ready), daemon=True)
    watch.start()
    try:
        if not ready.wait(10):
            raise RuntimeError("Monitor unavailable")
        with (out / "process.jsonl").open("x") as ledger:
            for engine in ENGINES:
                for role in ("trace", "control"):
                    dest = out / f"{engine}_{role}"
                    dest.mkdir()
                    env = environment(engine, build)
                    env.pop("DYLD_INSERT_LIBRARIES", None)
                    if role == "trace":
                        env["DYLD_INSERT_LIBRARIES"] = str(lib)
                    start = stamp()
                    t = perf_counter_ns()
                    with (dest / "log.txt").open("x") as log:
                        proc = subprocess.run(
                            [sys.executable, "-B", __file__, "worker", str(dest), role],
                            env=env,
                            stdout=log,
                            stderr=log,
                            cwd=out,
                        )
                    record = dict(
                        engine=engine,
                        role=role,
                        start=start,
                        stop=stamp(),
                        wall_s=(perf_counter_ns() - t) / 1e9,
                        rc=proc.returncode,
                    )
                    print(json.dumps(record), file=ledger, flush=True)
                    print(record, flush=True)
                    proc.check_returncode()
                    logs = (dest / "log.txt").read_text()
                    if engine == "v16":
                        assert "V16 2,7,8,9,0,256 0" in logs and "V14 5 42 40 36" in logs
                    elif engine == "loop":
                        assert "BCC rect 32 30 24 0.7 " in logs
    finally:
        stopping.set()
        watch.join()


if __name__ == "__main__":
    if sys.argv[1:2] == ["worker"]:
        worker(Path(sys.argv[2]), sys.argv[3] == "trace")
    else:
        parser = argparse.ArgumentParser(description=__doc__)
        parser.add_argument("out", type=Path)
        parser.add_argument("--build", type=Path, required=True)
        parser.add_argument("--thermal", type=Path, required=True)
        args = parser.parse_args()
        launch(args.out.resolve(), args.build.resolve(), args.thermal.resolve())
