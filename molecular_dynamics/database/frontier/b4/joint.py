"""Supplemental diagnostic: first-hit location jointly with path length."""

import sys
from pathlib import Path

import numpy as np
import pyarrow.parquet as pq

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE / "v2"), str(HERE / "v3")]
import fixed as f
import production as prod

EDGES = np.array([24, 40, 56, 72, 104, 152])


def exact(m):
    q, share, cdf, flux = f.chain.reference(m)
    p = m.p
    left = f.GATE - 13

    def first(live, win, idx):
        move = p[live][:, live]
        hit = p[live][:, win].sum(1)
        rows = np.flatnonzero(live).searchsorted(idx)
        h = np.zeros((len(idx), len(cdf)))
        for k in range(1, len(cdf)):
            h[:, k] = hit[rows]
            hit = move @ hit
        return h

    a = first((f.X < 0) & ~f.A, f.A, left)
    b = first(f.FREE, f.B, f.GATE)
    values = []
    for l, r, weight in zip(a, b, f.chain.edge_mass(m, left), strict=True):
        lengths = np.convolve(l, r) * weight / flux
        # The selected interface edge costs one extra step.
        bins = np.searchsorted(EDGES, np.arange(len(lengths)) + 1, side="right")
        values.append(np.bincount(bins, weights=lengths, minlength=len(EDGES) + 1))
    ref = np.array(values)
    np.testing.assert_allclose(ref.sum(1), share, rtol=1e-9, atol=1e-12)
    np.testing.assert_allclose(ref.sum(0).cumsum()[:-1], cdf[EDGES - 1], rtol=1e-9)
    return ref


def compare(m, folder, ref, tag, method):
    counts = np.zeros_like(ref)
    for chunk in pq.ParquetFile(folder / "paths.parquet").iter_batches(
        batch_size=4096, columns=["nodes"]
    ):
        values = chunk.column(0)
        sizes = np.diff(values.offsets.to_numpy())
        assert values.offset == 0
        gate = f.check(m, values.values.to_numpy(), sizes) - f.GATE[0]
        cols = np.searchsorted(EDGES, sizes - 1, side="right")
        np.add.at(counts, (gate, cols), 1)
    rng = np.random.default_rng([202612309, tag, f.METHODS.index(method)])
    n = int(counts.sum())
    tv = abs(counts / n - ref).sum() / 2
    null = rng.multinomial(n, (ref / ref.sum()).ravel(), size=4096)
    limits = np.quantile(abs(null / n - ref.ravel()).sum(1) / 2, [0.5, 0.95, 0.99])
    return dict(
        run=tag,
        case=m.case,
        method=method,
        n=n,
        tv=tv,
        null_median=limits[0],
        null95=limits[1],
        null99=limits[2],
    )


if __name__ == "__main__":
    rows = []
    for name in f.CASES:
        m = f.chain.model(name)
        ref = exact(m)
        for method in f.METHODS:
            rows.append(compare(m, f.OUT / f"{name}-{method}", ref, 2, method))
            if name == "high":
                rows.append(compare(m, prod.OUT / method, ref, 3, method))
    f.write(HERE, "joint.csv", rows)
