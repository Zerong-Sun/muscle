"""Create new predictions and a freeze manifest. No scoring imports."""

import csv
import hashlib
import json
import platform
import sys
import time
from pathlib import Path

import numpy as np
from field import CASES, A, oracle
from search import ARMS, COST, ROUNDS, search

HERE = Path(__file__).resolve().parent
SEEDS = 64
SOURCES = ["field.py", "search.py", "run.py", "judge.py", "verify.py"]


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def write_csv(path, rows):
    with path.open("x", newline="") as f:
        out = csv.DictWriter(f, list(rows[0]), lineterminator="\n")
        out.writeheader()
        out.writerows(rows)


def run(out):
    out.mkdir(parents=True, exist_ok=False)
    t = time.perf_counter()
    versions = {name: digest(HERE / name) for name in SOURCES}
    predictions, snapshots, ledger = [], [], []
    for case_idx, case in enumerate(CASES):
        force = oracle(case)
        for rep in range(SEEDS):
            seed = 31000 + case_idx * SEEDS + rep
            for j in range(len(ARMS)):
                arm = ARMS[(j + rep) % len(ARMS)]
                key = dict(case=case, seed=seed, arm=arm)
                start, cpu = time.perf_counter(), time.process_time()
                for record, paths in search(arm, A, force, seed):
                    predictions.append(dict(**key, **record))
                    snapshots.append(paths)
                ledger.append(
                    dict(
                        **key,
                        forces=COST * ROUNDS,
                        wall_s=time.perf_counter() - start,
                        cpu_s=time.process_time() - cpu,
                    )
                )
    write_csv(out / "predictions.csv", predictions)
    write_csv(out / "costs.csv", ledger)
    np.savez_compressed(out / "paths.npz", paths=np.array(snapshots))
    frozen = dict(
        source=versions,
        files={name: digest(out / name) for name in ["predictions.csv", "costs.csv", "paths.npz"]},
        python=platform.python_version(),
        numpy=np.__version__,
        machine=platform.machine(),
        system=platform.platform(),
        wall_s=time.perf_counter() - t,
        frozen=time.strftime("%Y-%m-%dT%H:%M:%S%z"),
    )
    (out / "freeze.json").write_text(json.dumps(frozen, indent=2) + "\n")


if __name__ == "__main__":
    run(Path(sys.argv[1]))
