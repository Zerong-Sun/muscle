"""Binary32 CPU check of single-word SI4 charge spreading, no OpenMM needed."""

import json
import re

import numpy as np
from run import BASE, MD, V1

SCALE = 2**28
SITE = V1 / "build/mesh/sites.json"
KERNEL = V1 / "build/gpu/si4/si4.cl"
site = json.loads(SITE.read_text())
BOX = np.asarray(site["box"], dtype=np.float32)
Q = np.array(site["q"] + [-0.834, 0.417, 0.417] * site["tip3p"], dtype=np.float32)
SHAPE = np.asarray(re.findall(r"c[0-4]=(-?\.\d+)f", KERNEL.read_text()), dtype=np.float32)
assert len(SHAPE) == 5 and len(Q) == 8867


def node_bound(x, nz):
    """Sum absolute rounded contributions per node, bounding every partial sum."""
    n = np.array([32, 30, nz], dtype=np.int32)
    x = x.astype(np.float32)
    centered = (x - np.rint(x / BOX).astype(np.float64) * BOX).astype(np.float32)
    u = centered * (n.astype(np.float32) / BOX)
    c0, c1, c2, c3, c4 = SHAPE
    bound = 0
    for offset in (0.0, 0.5):
        g = u - np.float32(offset)
        origin = np.floor(g)
        t = g - origin
        a = 2 * t - 1
        r = a * a
        z = (1 - r) * (1 - r)
        s = 0.5 * (c0 - t * (1 - t)) + z * (c1 + r * c3)
        b = 0.125 - 0.75 * c0 + (0.25 * c0 - 0.125) * r + z * (c2 + r * c4)
        m, p = 0.5 * (s + a * b), 0.5 * (s - a * b)
        w = np.stack((m, 1 - t - 2 * m + p, t + m - 2 * p, p))
        assert w.dtype == np.float32 and np.max(abs(w.sum(axis=0) - 1)) < 1e-6
        ids = (origin.astype(np.int32)[None] + np.arange(-1, 3, dtype=np.int32)[:, None, None]) % n
        sums = np.zeros(n.prod(), dtype=np.int64)
        for i, j, k in np.ndindex((4, 4, 4)):
            idx = (ids[i, :, 0] * n[1] + ids[j, :, 1]) * n[2] + ids[k, :, 2]
            value = ((Q * w[k, :, 2]) * w[i, :, 0]) * w[j, :, 1]
            # Binary64 sums represent integers exactly for these input sizes.
            rounded = np.abs(np.rint(value * np.float32(SCALE))).astype(np.float64)
            assert rounded.sum() < 2**53
            sums += np.bincount(idx, weights=rounded, minlength=sums.size).astype(np.int64)
        bound = max(bound, int(sums.max()))
    assert bound < 2**31
    return bound


def static_bounds():
    rows = []
    with (
        np.load(BASE / "v16/held.npz") as h,
        np.load(MD / "gpu/results/v1/ns_stock_202.frames.npz") as late,
    ):
        for phase, frames in (("accuracy", h["x"]), ("holdout", late["x"][1::2])):
            for i, x in enumerate(frames):
                for z in (24, 26):
                    b = node_bound(x, z)
                    rows.append(dict(phase=phase, frame=i, z=z, max_abs_sum=b, max_e=b / SCALE))
    return rows
