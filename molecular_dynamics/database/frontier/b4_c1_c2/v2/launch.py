"""Time four independent GPU worker processes. No automatic retries."""

import os
import platform
import subprocess
import sys
from time import perf_counter

import numpy as np

from design import BASE, HERE, ORDER, ROOT, digest, dump, read, table, validate

OUT = HERE / "results/Villin-002"


def launch(dest):
    t = perf_counter()
    import openmm

    validate()
    source = [HERE / k for k in ("design.py", "worker.py", "launch.py", "PROTOCOL.md")]
    source += [BASE / "physical" / k for k in ("common.py", "physics.py", "design.json")]
    hashes = {str(f.relative_to(HERE.parents[1])): digest(f) for f in source}
    env = dict(
        os.environ,
        OMP_NUM_THREADS="1",
        OPENBLAS_NUM_THREADS="1",
        VECLIB_MAXIMUM_THREADS="1",
        PYTHONDONTWRITEBYTECODE="1",
        OPENMM_CPU_THREADS="1",
        PYTHONPATH=str(HERE.parents[4]),
    )
    dest.mkdir(parents=True, exist_ok=False)
    dump(
        dest / "freeze.json",
        dict(
            source=hashes,
            order=ORDER,
            seed=ROOT,
            python=platform.python_version(),
            openmm=openmm.__version__,
            numpy=np.__version__,
            host=platform.platform(),
        ),
    )
    ledger = []
    for arm, half in ORDER:
        p = dest / f"{arm}-{half}"
        st = perf_counter()
        subprocess.run(
            [sys.executable, "-B", str(HERE / "worker.py"), str(p), arm, str(half)],
            env=env,
            check=True,
        )
        duration = perf_counter() - st
        if read(p / "receipt.json")["method"] != arm:
            raise ValueError("task changed")
        ledger.append(
            dict(method=arm, half=half, wall_s=duration, receipt=digest(p / "receipt.json"))
        )
    table(dest / "wall.csv", ledger)
    dump(
        dest / "completed.json",
        dict(
            elapsed_s=perf_counter() - t,
            wall=digest(dest / "wall.csv"),
            freeze=digest(dest / "freeze.json"),
        ),
    )


if __name__ == "__main__":
    launch(OUT)
