"""Reproduce the B1 panels in a fresh directory. Preserve all earlier runs."""

import argparse
import csv
import hashlib
import json
import os
import platform
import subprocess
import sys
import time
from datetime import datetime
from pathlib import Path
from tempfile import TemporaryDirectory

BASE = Path(__file__).resolve().parent
ARCHIVE = BASE / "results/2026-12-29"


def integrity():
    for line in (BASE / "LOCK.sha256").read_text().splitlines():
        value, name = line.split("  ")
        if hashlib.sha256((BASE / name).read_bytes()).hexdigest() != value:
            raise ValueError(f"changed protocol or input {name}")


def rebuild(dest):
    integrity()
    dest = dest.resolve()
    dest.mkdir(parents=True, exist_ok=False)
    env = dict(
        os.environ, VECLIB_MAXIMUM_THREADS="1", OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1"
    )
    fields = ["run", "step", "start", "wall_s", "cpu_s", "gpu_hours", "exit_code"]
    with TemporaryDirectory() as temp, (dest / "costs.csv").open("x", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields, lineterminator="\n")
        writer.writeheader()

        def execute(name, program, *args):
            stamp = datetime.now().astimezone().isoformat()
            wall, cpu = time.perf_counter(), os.times()
            cmd = [sys.executable, "-B", str(BASE / program), *args]
            process = subprocess.run(cmd, env=env, check=False)
            after = os.times()
            writer.writerow(
                dict(
                    run=name,
                    step=program,
                    start=stamp,
                    wall_s=time.perf_counter() - wall,
                    cpu_s=after.children_user
                    + after.children_system
                    - cpu.children_user
                    - cpu.children_system,
                    gpu_hours=0,
                    exit_code=process.returncode,
                )
            )
            stream.flush()
            process.check_returncode()

        for name, args in (("01-dev", ["--dev"]), ("02-controls", [])):
            work = Path(temp) / name
            execute(name, "fixtures.py", work, *args)
            execute(name, "run.py", dest / name, "--observations", work / "observations.npz")
            execute(name, "score.py", dest / name, work)
        execute("03-md", "run.py", dest / "03-md", "--real")
    integrity()
    log = dict(
        python=sys.version.split()[0],
        architecture=platform.machine(),
        protocol=hashlib.sha256((BASE / "LOCK.sha256").read_bytes()).hexdigest(),
        bytes_before_metadata=sum(f.stat().st_size for f in dest.rglob("*") if f.is_file()),
    )
    (dest / "run.json").write_text(json.dumps(log, indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("dest", type=Path, help="a new, nonexistent directory")
    rebuild(parser.parse_args().dest)
