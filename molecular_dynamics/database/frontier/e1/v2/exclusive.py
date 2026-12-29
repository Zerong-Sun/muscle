"""Guard and sample macOS compute clients during one formal E1 stage."""

import json
import os
import re
import subprocess
import sys
import time
from datetime import datetime
from pathlib import Path


def stamp():
    return datetime.now().astimezone().isoformat(timespec="milliseconds")


def inspect(previous=None):
    # Match compute clients, ignoring WindowServer and other desktop compositors.
    before = subprocess.check_output(["ps", "-A", "-o", "pid=,ppid="], text=True)
    reg = subprocess.check_output(
        ["ioreg", "-l", "-w0", "-r", "-c", "AGXDeviceUserClient"], text=True
    )
    all_clients = re.findall(r'"IOUserClientCreator" = "pid (\d+), ([^"]+)"', reg)
    assert all_clients
    compute = {
        int(pid)
        for pid, app in all_clients
        if re.search("python|gmx|openmm|metalbench|lammps|namd|julia|ollama|llama|mlx", app, re.I)
    }
    ps = subprocess.check_output(["ps", "-A", "-o", "pid=,ppid="], text=True)
    tree = [list(map(int, s.split())) for s in (before + ps).splitlines()]
    own = {os.getpid()}
    while True:
        more = {pid for pid, parent in tree if parent in own and pid not in own}
        if not more:
            break
        own.update(more)
    # A GUI can keep a Metal queue open for redraws. Record the background load.
    ticks = {}
    for item in reg.split("+-o AGXDeviceUserClient"):
        client = re.search(r'IOUserClientCreator" = "pid (\d+), ([^"]+)"', item)
        if client:
            pid, name = int(client[1]), client[2]
            group = (
                "compute"
                if pid in compute
                else ("renderer" if "blender" in name.lower() else "desktop")
            )
            key = (pid, group)
            ticks[key] = ticks.get(key, 0) + sum(
                int(x) for x in re.findall(r'accumulatedGPUTime"=(\d+)', item)
            )
    value = dict(
        time=stamp(), own=len(compute & own), foreign=len(compute - own), load1=os.getloadavg()[0]
    )
    now = time.monotonic_ns()
    if previous is not None:
        if previous:
            dt = now - previous["time"]
            for group in ("renderer", "desktop"):
                delta = sum(
                    max(v - previous["ticks"].get(k, v), 0)
                    for k, v in ticks.items()
                    if k[1] == group
                )
                value[group + "_pct"] = 100 * delta / dt
            if value["renderer_pct"] >= 10:
                value["foreign"] += 1
        previous.update(ticks=ticks, time=now)
    return value


def main(path, cmd):
    with path.open("x") as f:

        def emit(**row):
            print(json.dumps(row), file=f, flush=True)

        previous = {}
        inspect(previous)
        time.sleep(1)
        pre = inspect(previous)
        if pre["foreign"]:
            with path.with_suffix(".waiting").open("x") as wait:
                clean = 0
                while clean < 3:
                    print(json.dumps(pre), file=wait, flush=True)
                    time.sleep(2)
                    pre = inspect(previous)
                    clean = clean + 1 if not pre["foreign"] else 0
        emit(phase="before", **pre)
        p = subprocess.Popen(cmd)
        contaminated = False
        while p.poll() is None:
            sample = inspect(previous)
            contaminated |= bool(sample["foreign"])
            emit(phase="run", **sample)
            try:
                p.wait(timeout=0.5)
            except subprocess.TimeoutExpired:
                pass
        emit(phase="end", rc=p.returncode, overlap=contaminated, time=stamp())
        if p.returncode or contaminated:
            raise SystemExit("Incomplete or shared run. Keep evidence and rerun separately.")


if __name__ == "__main__":
    main(Path(sys.argv[1]), sys.argv[2:])
