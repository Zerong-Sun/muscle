"""S07. Counterbalance S04 with three more seed pairs, reversing each block's full job order."""

import json
import os
import subprocess
import sys
from pathlib import Path
from threading import Event, Thread
from time import perf_counter as clock

import explicit
from campaign import HERE, MD, digest, environment, observe, stamp


def jobs():
    for block in (1, 2, 3):
        for job in reversed(list(explicit.jobs("S04"))):
            if job["block"] == block:
                yield dict(job, block=block + 3, seeds=[s + 2000 for s in reversed(job["seeds"])])


def main(out, thermal, build):
    out.mkdir(parents=True)
    os.chdir(out)
    files = [
        HERE / f
        for f in (
            "worker.py",
            "campaign.py",
            "explicit.py",
            "protocol.json",
            "thermal.m",
            "mirror.py",
        )
    ]
    files += [MD / "gpu/src/run.py", MD / "gpu/results/v1/system.json"]
    files += [
        MD / "data/v1" / f
        for f in ("warm.gro", "topol.top", "topol_Protein.itp", "topol_Other2.itp")
    ]
    record = dict(
        stage="S07",
        start=stamp(),
        python=sys.version.split()[0],
        sources={str(p.relative_to(MD)): digest(p) for p in files},
        jobs=list(jobs()),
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
    monitor = Thread(target=observe, args=(out / "load.jsonl", thermal, stop, ready), daemon=True)
    monitor.start()
    try:
        assert ready.wait(10)
        with (out / "process.jsonl").open("x") as ledger:
            for slot, job in enumerate(record["jobs"]):
                dest = out / f"{slot:03d}"
                dest.mkdir()
                cmd = [
                    sys.executable,
                    "-B",
                    str(HERE / "explicit.py"),
                    "worker",
                    str(dest),
                    job["mode"],
                    *map(str, job["seeds"]),
                ]
                env = environment(job["engine"], build)
                with (dest / "log.txt").open("x") as log:
                    start = stamp()
                    t = clock()
                    p = subprocess.run(cmd, env=env, stdout=log, stderr=log)
                    wall = clock() - t
                print(
                    json.dumps(
                        dict(slot=slot, start=start, end=stamp(), wall_s=wall, rc=p.returncode)
                    ),
                    file=ledger,
                    flush=True,
                )
                print(slot, job, round(wall, 3), flush=True)
                p.check_returncode()
    finally:
        stop.set()
        monitor.join()


if __name__ == "__main__":
    main(*[Path(x).resolve() for x in sys.argv[1:]])
