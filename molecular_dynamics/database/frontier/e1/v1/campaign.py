"""Serialize E1 jobs, lock schedules before launch and account for process exits."""

import argparse
from datetime import datetime
from hashlib import sha256
import json
import os
from pathlib import Path
import platform
import re
import subprocess
import sys
from threading import Event, Thread
import time

HERE = Path(__file__).resolve().parent
PLAN = json.loads((HERE / "protocol.json").read_text())
MD = HERE.parents[3]


def digest(p):
    return sha256(p.read_bytes()).hexdigest()


def schedule(stage):
    cfg = PLAN[stage]
    arms = cfg["arms"]
    names = list(PLAN["domains"]) if stage == "S01" else ["villin"]
    for r in range(cfg["rounds"]):
        for name in names[r:] + names[:r]:
            i = names.index(name)
            base = cfg["first_seed"] + (r * len(names) + i) * cfg["replicas"]
            seeds = list(range(base, base + cfg["replicas"]))
            for j, engine in enumerate(["stock"] if stage == "S01" else arms[r:] + arms[:r]):
                modes = arms if stage == "S01" else ["cold", "resident"]
                for mode in modes[:: (-1 if (r + i + j) % 2 else 1)]:
                    for group in [[s] for s in seeds] if mode == "cold" else [seeds[::-1]]:
                        yield dict(block=r + 1, domain=name, engine=engine, mode=mode, seeds=group)


def environment(engine, build):
    e = {
        k: v
        for k, v in os.environ.items()
        if not k.startswith(("OPENMM_", "BCC_", "V1", "MD_", "PYTHON", "PROFILE_", "G2_"))
    }
    e.update(
        PYTHONDONTWRITEBYTECODE="1",
        VECLIB_MAXIMUM_THREADS="1",
        OPENBLAS_NUM_THREADS="1",
        OMP_NUM_THREADS="1",
        GMX_INC=e.get("GMX_INC", "/opt/homebrew/share/gromacs/top"),
    )
    if engine != "stock":
        sys.path.insert(0, str(MD / "gpu/diagnosis/v16"))
        import tasks

        cfg = tasks.config("large")
        for k in (
            "WG",
            "NARROW",
            "EW",
            "SKIN",
            "CENTER",
            "MOTION",
            "LOCAL_RANK",
            "MD_TORQUE",
            "MD_REG",
            "MD_JOIN",
            "MD_BOND",
            "MD_CARRY",
            "MD_CM",
            "MD_SYNC",
            "MD_POLISH_TIGHT",
            "V13_ORDER",
            "V14_ORDER",
            "V14_FAST",
            "V14_PERIOD",
            "V16_LAYOUT",
        ):
            e[k] = cfg[k]
        e["OPENMM_PLUGIN_DIR"] = str(build / ("tileplugin" if engine == "v16" else "testg"))
        if engine == "loop":
            e.update(BCC_GREEN=str(build / "rect/green.bin"), V13_BOUNDS="normal", G2_WG="64")
    return e


def stamp():
    return datetime.now().astimezone().isoformat(timespec="milliseconds")


def observe(path, thermal, stop, ready):
    with path.open("x") as stream:
        while not stop.is_set():
            row = dict(time=stamp(), load1=os.getloadavg()[0])
            try:
                sensors = json.loads(subprocess.check_output([thermal]))
                row["die_max_C"] = max(v for k, v in sensors.items() if k.startswith("PMU tdie"))
                row["thermal_state"] = sensors["thermal_state"]
                reg = subprocess.check_output(
                    ["ioreg", "-r", "-c", "AGXAccelerator", "-d", "1", "-w0"], text=True
                )
                row["gpu_pct"] = int(re.search(r'"Device Utilization %"=(\d+)', reg)[1])
                processes = subprocess.check_output(["ps", "-A", "-o", "command="], text=True)
                row["other_v17"] = sum(
                    "/v17/device17.py " in p
                    and " trace " in p
                    and " 500000 " in p
                    and "MacOS/Python" in p
                    and "zsh" not in p
                    for p in processes.splitlines()
                )
            except Exception as exc:
                row["unavailable"] = type(exc).__name__
            print(json.dumps(row), file=stream, flush=True)
            ready.set()
            stop.wait(1)


def run(stage, out, thermal, build):
    out.mkdir(parents=True)
    jobs = list(schedule(stage))
    files = [HERE / f for f in ("worker.py", "campaign.py", "protocol.json", "thermal.m")]
    files += (
        sorted((HERE / "inputs").glob("*"))
        if stage == "S01"
        else [
            MD / "gpu/src/run.py",
            *(
                MD / "data/v1" / f
                for f in ("warm.gro", "topol.top", "topol_Protein.itp", "topol_Other2.itp")
            ),
        ]
    )
    record = dict(
        stage=stage,
        start=stamp(),
        python=sys.version.split()[0],
        system=platform.platform(),
        sources={str(p.relative_to(MD)): digest(p) for p in files},
        jobs=jobs,
    )
    if stage == "S02":
        record["plugins"] = {
            f: digest(build / f)
            for f in (
                "testg/libOpenMMOpenCL.dylib",
                "tileplugin/libOpenMMOpenCL.dylib",
                "rect/green.bin",
            )
        }
    (out / "plan.json").write_text(json.dumps(record, indent=2) + "\n")
    stop, ready = Event(), Event()
    watch = Thread(target=observe, args=(out / "load.jsonl", thermal, stop, ready), daemon=True)
    watch.start()
    try:
        assert ready.wait(10)
        with (out / "process.jsonl").open("x") as ledger:
            for slot, row in enumerate(jobs):
                dest = out / f"{slot:03d}"
                dest.mkdir()
                e = environment(row["engine"], build)
                args = [
                    sys.executable,
                    "-B",
                    str(HERE / "worker.py"),
                    str(dest),
                    row["domain"],
                    row["mode"],
                    *map(str, row["seeds"]),
                ]
                start = stamp()
                with (dest / "log.txt").open("x") as log:
                    t = time.perf_counter()
                    p = subprocess.run(args, env=e, stdout=log, stderr=log)
                    wall = time.perf_counter() - t
                print(
                    json.dumps(
                        dict(slot=slot, start=start, end=stamp(), wall_s=wall, rc=p.returncode)
                    ),
                    file=ledger,
                    flush=True,
                )
                print(slot, row, round(wall, 3), flush=True)
                p.check_returncode()
                log = (dest / "log.txt").read_text()
                if row["engine"] == "v16":
                    assert "V16 2,7,8,9,0,256 0" in log and "V14 5 42 40 36" in log
                if row["engine"] == "loop":
                    assert "BCC rect 32 30 24 0.7 " in log
    finally:
        stop.set()
        watch.join()


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("stage", choices=["S01", "S02"])
    parser.add_argument("out", type=Path)
    parser.add_argument("--thermal", type=Path, required=True)
    parser.add_argument("--build", type=Path)
    args = parser.parse_args()
    if args.stage == "S02" and args.build is None:
        parser.error("S02 requires --build")
    run(args.stage, args.out.resolve(), args.thermal.resolve(), args.build and args.build.resolve())
