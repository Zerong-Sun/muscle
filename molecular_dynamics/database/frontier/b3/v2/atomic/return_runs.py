"""Additional unbiased starts. No nomination coordinates or target labels as inputs."""

import json
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from search_atomic import Model, save_csv, sha


def run(args):
    start, out, index = args
    t = time.monotonic()
    c = time.process_time()
    stream = 8720010 + index
    m = Model(start, stream)
    f, _, e = m.run(m.x, None, stream + 10, n=300)
    path = out / f"return_{index}.npz"
    np.savez_compressed(path, frames=f.astype("f4"), energy=e)
    return dict(
        replica=index,
        stream=stream,
        velocity=stream + 10,
        steps=15000,
        ps=30,
        cpu_s=time.process_time() - c,
        wall_s=time.monotonic() - t,
        filename=path.name,
        sha256=sha(path),
    )


if __name__ == "__main__":
    start, out = map(Path, sys.argv[1:3])
    t = time.monotonic()
    out.mkdir()
    with ProcessPoolExecutor(4) as ex:
        rows = list(ex.map(run, [(start, out, k) for k in range(1, 7)]))
    save_csv(out / "costs.csv", rows)
    lock = dict(
        start=sha(start),
        code=sha(__file__),
        plan=sha("RETURN.md"),
        model=sha("search_atomic.py"),
        elapsed=time.monotonic() - t,
        costs=sha(out / "costs.csv"),
    )
    (out / "freeze.json").write_text(json.dumps(lock, indent=2) + "\n")
    print(sha(out / "freeze.json"))
