"""Fresh V9 launches with the same MD observation and minimization schedule as V7."""

import argparse
import hashlib
import json
import os
import subprocess
import sys
from pathlib import Path
from time import perf_counter

HERE = Path(__file__).resolve().parent
V7 = HERE.parent / "v7"


def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def generate(out):
    sys.path.insert(0, str(V7))
    import evaluate as e
    import generate as g
    import local_frames as lf
    import numpy as np

    start = perf_counter()
    g.run(Path(os.environ["H5"]), out / "original")
    archive = out / "original/bridges.npz"
    with np.load(archive) as x:
        data = dict(x)
    with np.load(lf.OUT7 / "bridges.npz") as prev:
        np.testing.assert_array_equal(data["raw"], prev["raw"])
    prep = perf_counter()
    data["raw"] = lf.fit(data["raw"])
    assert not e.chirality(data["raw"]).any()
    gen = perf_counter()
    np.savez_compressed(out / "bridges.npz", **data)
    lf.c.dump(
        out / "proposal.json",
        dict(
            archive=digest(out / "bridges.npz"),
            old_sha=digest(archive),
            reproduce_s=prep - start,
            fit_s=gen - prep,
            save_s=perf_counter() - gen,
        ),
    )


def run(out):
    t = perf_counter()
    out.mkdir(parents=True, exist_ok=False)
    (out / "original").mkdir()
    files = [
        "PROTOCOL.md",
        "run.py",
        "local_frames.py",
        "../v7/common.py",
        "../v7/generate.py",
        "../v7/gpu.py",
        "../../internal/system_md.py",
    ]
    locked = {k: digest(HERE / k) for k in files}
    times = {}
    for stage, py in [("build", sys.executable), ("gpu", os.environ["P"])]:
        tick = perf_counter()
        subprocess.run([py, "-B", str(HERE / "run.py"), str(out), "--stage", stage], check=True)
        times[stage] = perf_counter() - tick
    times["total"] = perf_counter() - t
    with (out / "wall.json").open("x") as f:
        json.dump(dict(sources=locked, times=times, md_hash=digest(out / "md.json")), f, indent=2)


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("out", type=Path)
    cli.add_argument("--stage", choices=["build", "gpu"])
    args = cli.parse_args()
    if args.stage == "gpu":
        sys.path.insert(0, str(V7))
        import gpu

        gpu.c.SEED = 409331
        gpu.run(args.out)
    elif args.stage == "build":
        generate(args.out)
    else:
        run(args.out)
