"""Bound a single otherwise unconstrained distance with recursive isometric enclosures."""

import json
from pathlib import Path
from time import perf_counter

import numpy as np
from scipy.spatial.transform import Rotation
from topology29 import HERE, chain

DOMAIN = "1ha8A00"
MARGIN = 1.0e-8


def support(c):
    a, b = c.base.targets[-1]
    np.testing.assert_array_equal([a, b], c.ca[[28, 32]])
    take = []
    for i, mask in enumerate(c.masks):
        if mask[a] == mask[b] or a in c.pairs[i] or b in c.pairs[i]:
            continue
        assert not mask[a] and mask[b]
        take.append(i)
    take = np.asarray(take)
    assert (c.kind[take] == "backbone").all()
    assert all(np.all(c.masks[j] <= c.masks[i]) for i, j in zip(take[:-1], take[1:], strict=True))
    return a, b, take


def enclosure(c, mid, radius):
    a, b, axes = support(c)
    x = np.broadcast_to(c.x[b], (len(mid), 3)).copy()
    error = np.zeros_like(mid)
    for k in reversed(range(len(axes))):
        index = axes[k]
        origin = c.x[c.pairs[index, 0]]
        direction = c.axis[index]
        relative = x - origin
        r = np.linalg.norm(np.cross(direction, relative), axis=1)
        error[:, k] = 2 * r * np.sin(0.5 * radius[:, k])
        rot = Rotation.from_rotvec(mid[:, k, None] * direction).as_matrix()
        x = origin + np.einsum("nij,nj->ni", rot, relative)
    central = np.linalg.norm(x - c.x[a], axis=1)
    return central, error


def run(out):
    begin = perf_counter()
    c = chain(DOMAIN)
    a, b, axes = support(c)
    radius = c.bound[axes][None, :]
    mid = np.zeros_like(radius)
    lower = np.inf
    upper = np.inf
    log = []
    for depth in range(31):
        d, error = enclosure(c, mid, radius)
        upper = min(upper, float(d.min()))
        low = d - error.sum(1) - MARGIN
        done = low > 0.83
        if done.any():
            lower = min(lower, float(low[done].min()))
        log.append(
            dict(depth=depth, tested=len(low), pruned=int(done.sum()), min_nm=float(low.min()))
        )
        if done.all() or depth == 30:
            break
        radius = radius[~done].copy()
        idx = error[~done].argmax(1)
        rows = np.arange(len(idx))
        radius[rows, idx] *= 0.5
        shift = np.zeros_like(radius)
        shift[rows, idx] = radius[rows, idx]
        mid = np.vstack([mid[~done] + shift, mid[~done] - shift])
        radius = np.vstack([radius, radius])
    result = dict(
        domain=DOMAIN,
        atom_indices=[int(a), int(b)],
        axes=axes.tolist(),
        labels=[[c.labels[i], c.labels[j]] for i, j in c.pairs[axes]],
        halfwidth_rad=c.bound[axes].tolist(),
        log=log,
        pruned=sum(z["pruned"] for z in log),
        possible=int((~done).sum()),
        volume_pruned=sum(z["pruned"] * (0.5 ** z["depth"]) for z in log),
        lower_nm=lower if done.all() else None,
        observed_center_min_nm=upper,
        elapsed=perf_counter() - begin,
    )
    with Path(out).open("x") as f:
        json.dump(result, f, indent=2, allow_nan=False)
    print("remaining", result["possible"], "lower", result["lower_nm"], "boxes", result["pruned"])


if __name__ == "__main__":
    run(HERE / "results/bound.json")
