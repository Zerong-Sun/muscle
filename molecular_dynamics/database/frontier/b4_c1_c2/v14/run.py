"""A timed conditional generation and unrestrained GPU run with the V9 seeds."""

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


def save(path, contents):
    with path.open("x") as stream:
        json.dump(contents, stream, indent=2, allow_nan=False)


def generate(out):
    import coordinates as c
    import numpy as np
    import scipy

    t = perf_counter()
    source = c.V9 / "bridges.npz"
    assert digest(source) == json.loads((c.V9 / "proposal.json").read_text())["archive"]
    with np.load(source) as archive:
        conditions = archive["raw"][:, [0, 4]]
        direction = archive["direction"]
    assert conditions.shape == (8, 2, 799, 3)
    loaded = perf_counter()
    seed = c.internal(conditions)
    objective = c.Projection(conditions[:, 0].astype(float))
    prepared = perf_counter()
    raw = seed.copy()
    rows = []
    for i in range(8):
        for j in range(1, 5):
            tick = perf_counter()
            xyz, summary = objective.solve(seed[i, j])
            assert np.isfinite(xyz).all()
            raw[i, j] = xyz
            rows.append(dict(path=i, node=j, projection_s=perf_counter() - tick, **summary))
        print("project", i, round(perf_counter() - prepared, 3), flush=True)
    built = perf_counter()
    values = dict(
        raw=raw.astype("f4"), seed=seed.astype("f4"), conditions=conditions, direction=direction
    )
    archive = out / "bridges.npz"
    with archive.open("xb") as stream:
        np.savez_compressed(stream, **values)
    with np.load(archive) as f:
        for key, x in values.items():
            np.testing.assert_array_equal(f[key], x)
    save(
        out / "proposal.json",
        dict(
            source=digest(source),
            archive=digest(archive),
            numpy=np.__version__,
            scipy=scipy.__version__,
            python=sys.version,
            rows=rows,
            read_s=loaded - t,
            initialize_s=prepared - loaded,
            projection_s=built - prepared,
            archive_s=perf_counter() - built,
        ),
    )


def run(out):
    start = perf_counter()
    out.mkdir(parents=True, exist_ok=False)
    assert digest(HERE / "PROTOCOL.md") == (HERE / "protocol.sha256").read_text().split()[0]
    files = [
        "run.py",
        "coordinates.py",
        "PROTOCOL.md",
        "protocol.sha256",
        "../v7/common.py",
        "../v7/gpu.py",
        "../../internal/system_md.py",
        "../../internal/data/1kwgA03.pdb",
        "../../internal/data/1kwgA03.bonds",
    ]
    lock = {k: digest(HERE / k) for k in files}
    save(out / "freeze.json", dict(lock=lock, seed=409331, atom_count=799))
    times = {}
    for stage, python in [("build", sys.executable), ("gpu", os.environ["P"])]:
        t = perf_counter()
        subprocess.run([python, "-B", str(HERE / "run.py"), str(out), "--stage", stage], check=True)
        times[stage] = perf_counter() - t
    times["total"] = perf_counter() - start
    save(
        out / "wall.json",
        dict(
            times=times,
            freeze=digest(out / "freeze.json"),
            md_hash=digest(out / "md.json"),
            proposal=digest(out / "proposal.json"),
        ),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("out", type=Path)
    parser.add_argument("--stage", choices=["build", "gpu"])
    args = parser.parse_args()
    if args.stage == "build":
        generate(args.out)
    elif args.stage == "gpu":
        sys.path.insert(0, str(V7))
        import gpu

        gpu.c.SEED = 409331
        gpu.run(args.out)
    else:
        run(args.out)
