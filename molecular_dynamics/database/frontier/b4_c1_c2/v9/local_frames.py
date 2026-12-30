"""Residue-local SO(3) interpolation with a shortest-arc CA-CB adjustment."""

import sys
from pathlib import Path

import numpy as np
from scipy.spatial.transform import Rotation

HERE = Path(__file__).resolve().parent
V7 = HERE.parent / "v7"
sys.path.insert(0, str(V7))
import common as c  # noqa: E402

OUT7 = V7 / "results/2026-12-30/V7"
SEED9 = 409331


def unit(v):
    n = np.linalg.norm(v, axis=-1, keepdims=True)
    if np.any(n < 1e-9):
        raise ValueError("degenerate axis")
    return v / n


def frame(x, n, a, b):
    axis = unit(x[:, n] - x[:, a])
    normal = unit(np.cross(axis, x[:, b] - x[:, a]))
    return np.stack([axis, np.cross(normal, axis), normal], axis=2)


def twist(x, axis, angles, ids):
    u = unit(axis)[:, None, :]
    v = x[:, ids]
    cosine = np.cos(angles)[:, None, None]
    sine = np.sin(angles)[:, None, None]
    x[:, ids] = (
        v * cosine
        + np.cross(u, v) * sine
        + u * np.sum(u * v, axis=-1, keepdims=True) * (1 - cosine)
    )


def fit(raw):
    result = raw.copy()
    atoms = {}
    for k, line in enumerate(c.lines):
        atoms.setdefault(line[22:26], []).append(k)
    adj = [set() for _ in c.lines]
    for i, j in np.loadtxt(c.DATA / (c.CODE + ".bonds"), dtype=int):
        adj[i].add(j)
        adj[j].add(i)
    for ids in atoms.values():
        names = {c.lines[j][12:16].strip(): i for i, j in enumerate(ids)}
        n, a, b = [names[k] for k in ("N", "CA", "C")]
        x, y = [raw[:, j][:, ids].astype(float) for j in [0, 4]]
        A, B = frame(x, n, a, b), frame(y, n, a, b)
        motion = Rotation.from_matrix(B @ A.swapaxes(-1, -2)).as_rotvec()
        u = (x - x[:, a : a + 1]) @ A
        v = (y - y[:, a : a + 1]) @ B
        gamma = next((names[k] for k in ("CG", "CG1", "OG", "OG1", "SG") if k in names), None)
        branch = []
        if gamma is not None and "CB" in names:
            cb = names["CB"]
            seen = {ids[cb]}
            queue = list(seen)
            for node in queue:
                for other in adj[node]:
                    if (node, other) == (ids[cb], ids[a]) or other in seen:
                        continue
                    seen.add(other)
                    queue.append(other)
            if seen.issubset(ids) and ids[a] not in seen:
                branch = [i for i, j in enumerate(ids) if j in seen]

                def azimuth(z, cb=cb, n=n, gamma=gamma):
                    ax = unit(z[:, cb])
                    normal = unit(np.cross(ax, z[:, n]))
                    return np.arctan2(
                        (z[:, gamma] * normal).sum(-1), (z[:, gamma] * np.cross(normal, ax)).sum(-1)
                    )

                angle = (azimuth(v) - azimuth(u) + np.pi) % (2 * np.pi) - np.pi
                twist(v, v[:, cb], -angle, branch)
        for j in range(1, 4):
            t = j / 4
            loc = (1 - t) * u + t * v
            if branch:
                twist(loc, loc[:, cb], t * angle, branch)
            R = Rotation.from_rotvec(t * motion).as_matrix() @ A
            result[:, j, ids] = (
                loc @ R.swapaxes(-1, -2) + (1 - t) * x[:, a : a + 1] + t * y[:, a : a + 1]
            )
    np.testing.assert_array_equal(result[:, [0, 4]], raw[:, [0, 4]])
    return result
