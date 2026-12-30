"""Conditional empirical two-centre interpolation in the aligned Cartesian frame."""

import os
from pathlib import Path
from time import perf_counter

import common as c
import h5py
import numpy as np


def proposals(x, q):
    rng = np.random.default_rng(c.SEED)
    paths, pairs, costs, dirs = [], [], [], []
    for d in (1, -1):
        src = np.flatnonzero(q * d <= -0.8)
        dst = np.flatnonzero(q * d >= 0.8)
        for i in rng.choice(src, 4, replace=False):
            a = rng.choice(dst, 8, replace=False)
            b = np.array([rng.choice(dst[dst != k]) for k in a])
            u = c.orient(x[a], x[i])
            v = c.orient(x[b], u)
            cost = np.mean(np.sum((u[:, c.ca] - x[i, c.ca]) ** 2, axis=2), axis=1) + np.mean(
                np.sum((u[:, c.heavy] - v[:, c.heavy]) ** 2, axis=2), axis=1
            )
            j = cost.argmin()
            paths.append(np.linspace(x[i], 0.85 * u[j] + 0.15 * v[j], 5))
            pairs.append(np.column_stack([np.full(8, i), a, b]))
            costs.append(cost)
            dirs.append(d)
    return dict(
        raw=np.array(paths, dtype="f4"),
        pairs=np.array(pairs),
        costs=np.array(costs),
        direction=np.array(dirs),
    )


def run(path, out):
    t = perf_counter()
    assert c.digest(path) == c.SHA
    assert c.digest(c.HERE / "PROTOCOL.md") == (c.HERE / "protocol.sha256").read_text().split()[0]
    with h5py.File(path) as f:
        x = np.concatenate([f[c.CODE + f"/320/{r}/coords"][:400] for r in [0, 1]]) / 10
    g = np.load(c.INPUT)["geometry"][0, :2].reshape(800, 96)
    setup = perf_counter()
    m = c.model()
    q = g / np.repeat([1000, 10000, 1000], [28, 60, 8]) @ m["weight"] + m["offset"]
    fit = perf_counter()
    data = proposals(x.astype(float), q)
    made = perf_counter()
    np.savez_compressed(out / "bridges.npz", **data, q=q)
    c.dump(
        out / "proposal.json",
        dict(
            source=c.SHA,
            geometry=c.digest(c.INPUT),
            model=c.digest(c.STATES),
            archive=c.digest(out / "bridges.npz"),
            read_s=setup - t,
            project_s=fit - setup,
            generate_select_s=made - fit,
            save_s=perf_counter() - made,
        ),
    )


if __name__ == "__main__":
    run(Path(os.environ["H5"]), Path(os.environ["OUT"]))
