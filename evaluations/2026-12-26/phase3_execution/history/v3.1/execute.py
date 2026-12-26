"""One isolated run per task and arm. Refuse overwrites and unsealed inputs."""

import hashlib
import json
import platform
import subprocess
import sys
import time
from datetime import UTC, datetime
from pathlib import Path

D = Path(__file__).resolve().parent


def sum256(raw):
    return hashlib.sha256(raw).hexdigest()


def canonical(x):
    return json.dumps(x, sort_keys=True, allow_nan=False, separators=(",", ":")).encode("ascii")


def check_lock():
    lock = json.loads((D / "before.json").read_text())
    for name, checksum in lock["sha256"].items():
        if sum256((D / name).read_bytes()) != checksum:
            raise ValueError(name)
    return sum256((D / "before.json").read_bytes())


def launch():
    pin = check_lock()
    cfg = json.loads((D / "protocol.json").read_text())
    tasks = json.loads((D / "anonymous.json").read_text())
    if len(tasks) != 20 or cfg["retries"] != 0 or cfg["places"] != 1 or cfg["draws_per_arm"] != 32:
        raise ValueError("unexpected design")
    path = D / "receipts.jsonl"
    arms = cfg["arms"]
    with path.open("x") as stream:
        for i, (task, package) in enumerate(sorted(tasks.items())):
            # Balance first position across arms without data-dependent ordering.
            n = i % len(arms)
            for arm in arms[n:] + arms[:n]:
                inp = canonical(dict(task=task, arm=arm, input=package))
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
                result = json.loads(done.stdout)
                receipt = dict(
                    order=i,
                    input_sha256=sum256(inp),
                    **result,
                    end_to_end_wall_ns=elapsed,
                    overrun=result["cpu_ns"] > cfg["cpu_ns_cap"],
                    time_utc=datetime.now(UTC).isoformat(),
                )
                stream.write(canonical(receipt).decode() + "\n")
                stream.flush()
    record = {
        "before_sha256": pin,
        "receipts_sha256": sum256(path.read_bytes()),
        "python": platform.python_version(),
        "architecture": platform.machine(),
        "system": platform.system(),
        "clock": time.get_clock_info("process_time").implementation,
        "closed_utc": datetime.now(UTC).isoformat(),
    }
    with (D / "sealed.json").open("x") as f:
        json.dump(record, f, indent=2)
        f.write("\n")
    print(record)


if __name__ == "__main__":
    launch()
