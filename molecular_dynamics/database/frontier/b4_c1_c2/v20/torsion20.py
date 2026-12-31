"""A volume-preserving move in all Cartesian coordinates via nested distal rotations."""

import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent / "v19"), str(HERE.parent / "v18")]
import transport19 as prev  # noqa: E402


def depth_index(n, bonds, axes):
    graph = [set() for _ in range(n)]
    for a, b in bonds:
        graph[a].add(b)
        graph[b].add(a)
    depth = np.zeros(n, dtype=int)
    last = set(range(n))
    for a, b in axes:
        if a not in graph[b]:
            raise ValueError("not bonded")
        distal = {b}
        todo = [b]
        while todo:
            u = todo.pop()
            for v in graph[u] - distal:
                if u == b and v == a:
                    continue
                distal.add(v)
                todo.append(v)
        if a in distal or not distal <= last:
            raise ValueError("axes are cyclic or not nested")
        depth[list(distal)] += 1
        last = distal
    return depth


def turn(x, axes, depth, theta):
    a, b = axes.T
    v = x[b] - x[a]
    v /= np.linalg.norm(v, axis=1)[:, None]
    i, j, k = v.T
    z = np.zeros(len(v))
    cross = np.array([[z, -k, j], [k, z, -i], [-j, i, z]]).transpose(2, 0, 1)
    ang = theta[:, None, None]
    R = np.eye(3) + np.sin(ang) * cross + (1.0 - np.cos(ang)) * (cross @ cross)
    T = np.tile(np.eye(4), (len(a) + 1, 1, 1))
    T[1:, :3, :3] = R
    T[1:, :3, 3] = x[a] - np.einsum("ijk,ik->ij", R, x[a])
    stride = 1
    while stride < len(T):
        T[stride:] = T[:-stride] @ T[stride:]
        stride *= 2
    return np.einsum("ijk,ik->ij", T[depth, :3, :3], x) + T[depth, :3, 3]


def source():
    with np.load(prev.HERE / "results/data.npz") as f:
        ca, xs, anchors, ids, before = [
            f[key] for key in ("ca", "inputs", "anchors", "channels", "before")
        ]
    with np.load(prev.V18 / "paths.npz") as f:
        theta, axes = f["angles"][ids], f["axes"]
    bonds = np.loadtxt(HERE.parents[1] / "internal/data/1gcyA02.bonds", int)
    depth = depth_index(len(xs[0]), bonds, axes)
    return ca, xs, anchors, theta, axes, bonds, depth, before


def moves(data):
    ca, xs, anchors, theta, axes, bonds, depth, before = data
    rng = np.random.default_rng(prev.SEED)
    for t, x in enumerate(xs):
        q = prev.proposal(x, ca, anchors)
        choice = int(rng.choice(2 * q.size, p=np.tile(q.ravel() / 2, 2)))
        u = rng.random()
        for si, k, di in np.ndindex(2, len(theta), 2):
            index = si * q.size + 2 * k + di
            delta = (1 - 2 * di) * theta[k] * prev.SCALES[si]
            y = turn(x, axes, depth, delta)
            reverse = prev.proposal(y, ca, anchors)[k, 1 - di] / 2
            yield (t, si, k, di), x, y, delta, q[k, di] / 2, reverse, index == choice, u
