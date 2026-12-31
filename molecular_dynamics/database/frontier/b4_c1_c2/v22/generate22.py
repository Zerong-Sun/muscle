"""Generate a fixed main pool or paired geometry controls. No MD labels are read."""

import argparse
import hashlib
import json
import sys
import zipfile
from pathlib import Path
from time import perf_counter as clock

START = clock()
import branched22 as alg  # noqa: E402
import numpy as np  # noqa: E402
import scipy  # noqa: E402
from scipy.optimize import minimize  # noqa: E402

HERE = alg.HERE
b = alg.b
import collective as MODEL  # noqa: E402

OUT = HERE / "results"


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read(path):
    return json.loads(path.read_text())


def save(path, data):
    with path.open("x") as stream:
        json.dump(data, stream, indent=2, allow_nan=False)
        stream.write("\n")


def npz(path, **data):
    with path.open("xb") as stream:
        np.savez_compressed(stream, **data)
    with np.load(path) as z:
        for name, value in data.items():
            np.testing.assert_array_equal(z[name], value)


def development():
    # Only decompress the first two contiguous C-order replicas.
    with zipfile.ZipFile(MODEL.REF) as z, z.open("refs.npy") as stream:
        assert np.lib.format.read_magic(stream) == (1, 0)
        shape, fortran, dtype = np.lib.format.read_array_header_1_0(stream)
        assert shape == (5, 400, 56, 3) and not fortran and dtype.kind == "f"
        data = stream.read(2 * 400 * 56 * 3 * dtype.itemsize)
    dev = np.frombuffer(data, dtype=dtype).reshape(2, 400, 56, 3)
    edges = MODEL.fit(dev)
    for x, y in zip(edges, read(b.EDGES), strict=True):
        for key in x:
            np.testing.assert_allclose(x[key], y[key], atol=1.0e-10, rtol=1.0e-10)
    return dict(
        edges=edges,
        replicas=[0, 1],
        start_sha=digest(b.A),
        development_sha=hashlib.sha256(data).hexdigest(),
    )


def optimize(chain, arm, prior, theta, scale):
    if arm == "control":
        return minimize(
            chain.base.loss,
            theta[: chain.nbb],
            args=(scale, prior[: chain.nbb]),
            jac=True,
            method="L-BFGS-B",
            bounds=[(-0.42, 0.42)] * chain.nbb,
            options=dict(maxiter=110, ftol=1.0e-9),
        )
    widths = chain.bound.copy()
    if arm == "locked":
        widths[chain.nbb :] = 0.0
    return minimize(
        chain.loss,
        theta,
        args=(scale, prior),
        method="L-BFGS-B",
        jac=True,
        bounds=list(zip(-widths, widths, strict=True)),
        options=dict(maxiter=140, ftol=1.0e-9),
    )


def generate(chain, out, arm):
    t = clock()
    items, positions, angles, priors = [], [], [], []
    prefix = "" if arm == "joint" else arm + "_"
    for block in range(4):
        prior = chain.prior(block)
        theta = np.zeros(chain.n)
        priors.append(prior)
        for slot, scale in enumerate(alg.SCALES):
            now = clock()
            result = optimize(chain, arm, prior, theta, scale)
            theta = np.zeros(chain.n)
            theta[: len(result.x)] = result.x
            path = np.array([chain.map(t * theta) for t in np.linspace(0, 1, 5)])
            assert np.isfinite(path).all()
            items.append(
                dict(
                    id=4 * block + slot,
                    block=block,
                    slot=slot,
                    scale=scale,
                    loss=float(result.fun),
                    iterations=int(result.nit),
                    converged=bool(result.success),
                    message=str(result.message),
                    calls=int(result.nfev),
                    elapsed_s=clock() - now,
                )
            )
            positions.append(path)
            angles.append(theta)
        print(arm, block, round(clock() - t, 3), flush=True)
    made = clock()
    for record, path in zip(items, positions, strict=True):
        record["nodes"] = [chain.check(x) for x in path]
        record["valid"] = all(x["ok"] for x in record["nodes"])
    scored = clock()
    paths = np.array(positions)
    file = out / (prefix + "paths.npz")
    npz(
        file,
        paths=paths,
        angles=np.array(angles),
        priors=np.array(priors),
        axes=chain.pairs,
        ca=chain.ca,
        kinds=chain.kind,
    )
    selected = [row["id"] for row in items if row["valid"]]
    report = dict(
        arm=arm,
        candidates=items,
        selected=selected,
        generation_s=made - t,
        screen_s=scored - made,
        archive_s=clock() - scored,
        elapsed_s=clock() - t,
        sha256=digest(file),
    )
    save(out / (prefix + "geometry.json"), report)
    return paths, report


def lock(out):
    sources = {}
    for line in (HERE / "protocol.sha256").read_text().splitlines():
        sha, name = line.split()
        assert digest(HERE / name) == sha
        sources[name] = sha
    assert digest(b.A) == "e2448386a4bab4cc1f9b682754f0678ef8ad635789922a7c3fe842066f3fd899"
    save(
        out / "freeze.json",
        dict(
            sources=sources,
            seed=alg.SEED,
            scales=alg.SCALES,
            python=sys.version,
            numpy=np.__version__,
            scipy=scipy.__version__,
        ),
    )


def submit(out):
    out.mkdir(exist_ok=False, parents=True)
    lock(out)
    save(out / "development.json", development())
    chain = alg.Joint()
    save(
        out / "axes.json",
        [
            dict(
                index=i,
                kind=str(kind),
                atoms=[int(a), int(d)],
                labels=[chain.labels[a], chain.labels[d]],
                moving=int(chain.masks[i].sum() - 1),
                limit_rad=float(chain.bound[i]),
            )
            for i, ((a, d), kind) in enumerate(zip(chain.pairs, chain.kind, strict=True))
        ],
    )
    prepared = clock()
    paths, report = generate(chain, out, "joint")
    ids = np.arange(16)
    valid = np.array([x["valid"] for x in report["candidates"]])
    pool = out / "pool.npz"
    npz(
        pool,
        ids=ids,
        starts=paths[:, -1],
        valid=valid,
        ca=chain.ca,
        source=ids // 4,
        strength=ids % 4,
        scale=np.tile(alg.SCALES, 4),
    )
    sha = digest(pool)
    total = clock() - START
    receipt = dict(
        selected=report["selected"],
        generation_s=report["generation_s"],
        screen_s=report["screen_s"],
        correction_s=0.0,
        prepare_s=prepared - START,
        total_s=total,
        archive_other_s=total - (prepared - START) - report["generation_s"] - report["screen_s"],
        sha256=sha,
        paths_sha=report["sha256"],
        geometry_sha=digest(out / "geometry.json"),
        correction="none",
        units="nm",
        seed=alg.SEED,
    )
    save(out / "pool.partial", receipt)
    (out / "pool.partial").rename(out / "pool.json")
    print(receipt)


def controls(out):
    assert read(out / "pool.json")["sha256"] == digest(out / "pool.npz")
    chain = alg.Joint()
    for arm in ("locked", "control"):
        generate(chain, out, arm)
    save(out / "control_cost.json", dict(elapsed_s=clock() - START))


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("out", type=Path)
    cli.add_argument("stage", choices=["pool", "controls"])
    args = cli.parse_args()
    (submit if args.stage == "pool" else controls)(args.out)
