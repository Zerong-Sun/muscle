"""Run the fifth A control. 1kloA01 has no entries in the v1 review subset."""

import argparse
import json
import os
import time
from pathlib import Path

from run import DATA, HERE, THREADS, V1, digest, save, timecode, work


def extra():
    domain = "1kloA01"
    case = dict(domain=domain, key=domain + "_A", kind="A", source="")
    files = [
        DATA / (domain + ".pdb"),
        DATA / (domain + ".bonds"),
        V1 / "inputs" / (domain + ".npz"),
    ]
    return case, files


def supplement(folder):
    t = time.perf_counter()
    plan = json.loads((folder / "plan.json").read_text())
    case, files = extra()
    assert case not in plan["cases"] and len(plan["cases"]) == 21
    assert plan["code"] == digest(HERE / "run.py")
    jobs = [(folder, case, rep, 510210 + 1000 * rep) for rep in (1, 2)]
    manifest = dict(
        cases=[case],
        source={os.path.relpath(p, HERE): digest(p) for p in files},
        code=digest(HERE / "add_control.py"),
        runner=plan["code"],
        workers=1,
        threads=THREADS,
        started=timecode(),
        jobs=[(c["key"], r, s) for _, c, r, s in jobs],
    )
    save(folder / "control_plan.json", manifest)
    for job in jobs:
        row = work(job)
        print(row["run"], row["steps"], round(row["wall_s"], 3), row["error"], flush=True)
    save(folder / "control_clock.json", dict(wall_s=time.perf_counter() - t, finished=timecode()))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("out", type=Path)
    supplement(parser.parse_args().out)
