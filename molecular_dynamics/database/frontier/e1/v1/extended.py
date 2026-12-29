"""S06: two fresh replicas per system at 10 ps each. Replay the fixed S03 starting files."""

import json
import subprocess
import sys
from pathlib import Path
from threading import Event, Thread
from time import perf_counter as clock
from zipfile import ZipFile

import fixed
from campaign import HERE, MD, PLAN, digest, environment, observe, schedule, stamp

CFG = dict(PLAN["S01"], production_steps=5000, stride=100, first_seed=32101, rounds=1)


def jobs():
    for row in schedule("S01"):
        if row["block"] == 1:
            yield dict(row, seeds=[seed + 2000 for seed in row["seeds"]])


def main(out, thermal, frozen):
    out.mkdir(parents=True)
    files = [
        HERE / f
        for f in (
            "worker.py",
            "campaign.py",
            "protocol.json",
            "thermal.m",
            "fixed.py",
            "extended.py",
        )
    ]
    files += sorted((HERE / "inputs").glob("*"))
    record = dict(
        stage="S06",
        start=stamp(),
        python=sys.version.split()[0],
        config=CFG,
        sources={str(p.relative_to(MD)): digest(p) for p in files},
        jobs=list(jobs()),
    )
    with ZipFile(frozen) as z:
        for name in PLAN["domains"]:
            file = name + ".npz"
            (out / file).write_bytes(z.read(file))
        record["inputs"] = {k: digest(out / (k + ".npz")) for k in PLAN["domains"]}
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
                    __file__,
                    "worker",
                    str(dest),
                    job["domain"],
                    job["mode"],
                    *map(str, job["seeds"]),
                ]
                with (dest / "log.txt").open("x") as log:
                    start = stamp()
                    t = clock()
                    p = subprocess.run(cmd, env=environment("stock", None), stdout=log, stderr=log)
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
    if sys.argv[1] == "worker":
        PLAN["S01"] = CFG
        fixed.fixed_worker(
            Path(sys.argv[2]), sys.argv[3], sys.argv[4], list(map(int, sys.argv[5:]))
        )
    else:
        main(*[Path(x).resolve() for x in sys.argv[1:]])
