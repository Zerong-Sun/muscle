"""All-atom replay of the frozen search after unblinding."""

import csv
import sys
import tempfile
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT))
from search_atomic import ARMS, SEEDS, trial  # noqa: E402


def replay(pair):
    arm, seed = pair
    start = ROOT / "reference/public/start.pdb"
    label = f"{arm}_{seed}"
    original = ROOT / "results/2026-12-29/production" / label
    wall, cpu = time.perf_counter(), time.process_time()
    with tempfile.TemporaryDirectory(dir=HERE) as tmp:
        trial((start, Path(tmp), arm, seed))
        fresh = Path(tmp) / label
        report = dict(trial=label)
        with np.load(original / "trace.npz") as previous, np.load(fresh / "trace.npz") as next_run:
            for k in ("frames", "initial", "energy", "final_v"):
                a, b = previous[k], next_run[k]
                report[k + "_exact"] = int(np.array_equal(a, b))
                report[k + "_max_abs"] = float(np.abs(a - b).max())
        for name in ("pool.csv", "segments.csv", "challenges.csv"):
            if name == "pool.csv" and arm not in ("direct", "hybrid"):
                assert not (original / name).exists() and not (fresh / name).exists()
                report[name + "_exact"] = ""
                continue
            report[name + "_exact"] = int(
                (original / name).read_bytes() == (fresh / name).read_bytes()
            )
        report.update(cpu_s=time.process_time() - cpu, wall_s=time.perf_counter() - wall)
    return report


if __name__ == "__main__":
    first = [("direct", 6734), ("hybrid", 6734)]
    more = [(a, s) for s in SEEDS for a in ARMS if (a, s) not in first]
    tasks = first if sys.argv[2] == "first" else more
    with ProcessPoolExecutor(min(5, len(tasks))) as pool:
        records = list(pool.map(replay, tasks))
    with Path(sys.argv[1]).open("x", newline="") as f:
        w = csv.DictWriter(f, fieldnames=records[0], lineterminator="\n")
        w.writeheader()
        w.writerows(records)
    print(
        len(records),
        "reruns",
        sum(all(r[k] != 0 for k in r if k.endswith("_exact")) for r in records),
        "exact",
    )
