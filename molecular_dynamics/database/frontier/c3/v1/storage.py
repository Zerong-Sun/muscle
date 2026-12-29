"""Small archive helpers and append-only process accounting."""

import csv
import hashlib
import json
import time
from contextlib import contextmanager
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ARCHIVE = HERE / "results/2026-12-29/c3-001"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def save_json(path, obj):
    path.write_text(json.dumps(obj, ensure_ascii=False, allow_nan=False, indent=2) + "\n")


def table(path, rows):
    with path.open("x", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow(
                {
                    k: ("" if not np.isfinite(x) else f"{x:.10g}")
                    if isinstance(x, float | np.floating)
                    else x
                    for k, x in row.items()
                }
            )


@contextmanager
def timer(out, op, case="", repeat="", model=""):
    path = out / "costs.csv"
    a, b = time.perf_counter(), time.process_time()
    status = "failed"
    try:
        yield
        status = "ok"
    finally:
        row = dict(
            op=op,
            system=case,
            repeat=repeat,
            model=model,
            status=status,
            wall_seconds=round(time.perf_counter() - a, 7),
            process_s=round(time.process_time() - b, 7),
            gpu_hours=0,
        )
        new = not path.exists()
        with path.open("a", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=row, lineterminator="\n")
            if new:
                writer.writeheader()
            writer.writerow(row)
