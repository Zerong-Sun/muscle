"""Verify the frozen archive or run an isolated regression in a new directory."""

import argparse
import hashlib
import json
import platform
import subprocess
import sys
import time
from datetime import UTC, datetime
from pathlib import Path

from worker import ARMS, read_packet

D = Path(__file__).resolve().parent
BEFORE = "9c75ba07541bd2ee80b906bd062e27333aa4ad0b3471996619263605bff55c68"
LEGACY = {"worker.py", "execute.py"}


def sum256(raw):
    return hashlib.sha256(raw).hexdigest()


def canonical(x):
    return json.dumps(x, sort_keys=True, allow_nan=False, separators=(",", ":")).encode("ascii")


def check_lock():
    data = (D / "before.json").read_bytes()
    if sum256(data) != BEFORE:
        raise ValueError("unexpected 3.1 manifest")
    for name, checksum in read_packet(data)["sha256"].items():
        path = D / "history/v3.1" / name if name in LEGACY else D / name
        if sum256(path.read_bytes()) != checksum:
            raise ValueError(name)
    return BEFORE


def utc():
    return datetime.now(UTC).isoformat()


def current_files():
    return {
        name: sum256((D / name).read_bytes())
        for name in ("worker.py", "execute.py", "audit_run.py", "protocol.json", "anonymous.json")
    }


def jobs(tasks):
    for i, (task, package) in enumerate(sorted(tasks.items())):
        for offset in range(len(ARMS)):
            arm = ARMS[(i + offset) % len(ARMS)]
            yield i, task, arm, canonical(dict(task=task, arm=arm, input=package))


def isolated(inp):
    t = time.perf_counter_ns()
    done = subprocess.run(
        [sys.executable, "-B", "-I", "-S", str(D / "worker.py")],
        cwd=D,
        input=inp,
        stdout=subprocess.PIPE,
        check=True,
        timeout=10,
    )
    elapsed = time.perf_counter_ns() - t
    result = read_packet(done.stdout)
    return dict(**result, end_to_end_wall_ns=elapsed)


def write(directory, name, record):
    with (directory / name).open("xb") as f:
        f.write(canonical(record) + b"\n")


def launch(directory):
    # A failed attempt retains its partial log, never a completed seal.
    before = check_lock()
    cfg = read_packet((D / "protocol.json").read_bytes())
    tasks = read_packet((D / "anonymous.json").read_bytes())
    if len(tasks) != 20 or cfg["arms"] != list(ARMS) or cfg["retries"] or cfg["places"] != 1:
        raise ValueError("unexpected design")
    directory.mkdir()
    files = current_files()
    start = dict(
        before_sha256=before,
        files=files,
        started_utc=utc(),
        python=platform.python_version(),
        system=platform.system(),
        architecture=platform.machine(),
        purpose="regression_only",
    )
    write(directory, "start.json", start)
    log = directory / "receipts.jsonl"
    with log.open("xb") as stream:
        for i, _task, _arm, inp in jobs(tasks):
            result = isolated(inp)
            record = dict(
                order=i,
                input_sha256=sum256(inp),
                **result,
                overrun=result["cpu_ns"] > cfg["cpu_ns_cap"],
                time_utc=utc(),
            )
            stream.write(canonical(record) + b"\n")
            stream.flush()
    if current_files() != files or check_lock() != before:
        raise ValueError("run inputs changed")
    # The audit verifies each ID, result, clock and cap before issuing a completion record.
    from audit_run import check_repeat

    record = check_repeat(directory, unsealed=True)
    write(directory, "complete.json", record)
    return record


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--output", type=Path, required=True, help="new directory for regression only"
    )
    args = parser.parse_args()
    print(json.dumps(launch(args.output), indent=2))
