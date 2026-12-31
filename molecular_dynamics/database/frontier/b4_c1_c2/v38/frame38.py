"""Polar transport of heavy-atom distance differentials and moving hydrogen frames."""

import sys
from itertools import combinations
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "v37"))
import transport37 as tr  # noqa: E402


def graph_edges(idx, bonds):
    graph = {i: set() for i in idx}
    for a, b in bonds:
        if a in graph and b in graph:
            graph[a].add(b)
            graph[b].add(a)
    near = {}
    groups = []
    for a in graph:
        shell = seen = {a}
        neigh = {}
        for k, w in enumerate([1.0, 0.5, 0.15], 1):
            shell = set().union(*(graph[q] for q in shell)) - seen
            seen = seen | shell
            for b in sorted(shell):
                if a < b:
                    groups.append((a, b, w))
                if k <= 2:
                    neigh[b] = k
        near[a] = neigh
    return groups, near


def frames(anchors, p, near):
    out = {}
    for i in sorted(set(p)):
        options = []
        for j, k in combinations(sorted(near[i]), 2):
            a = tr.unit(anchors[:, j] - anchors[:, i])
            b = tr.unit(anchors[:, k] - anchors[:, i])
            score = np.linalg.norm(np.cross(a, b), axis=1).min() / (near[i][j] * near[i][k])
            options.append((score, j, k))
        val, j, k = max(options)
        assert val > 1e-3
        out[i] = (i, j, k)
    return np.array([out[i] for i in p])


def basis(x, frame):
    i, j, k = frame.T
    a = tr.unit(x[j] - x[i])
    t = np.cross(a, x[k] - x[i])
    if np.linalg.norm(t, axis=1).min() < 1.0e-10:
        raise ValueError("singular frame")
    c = tr.unit(t)
    return np.stack((a, np.cross(c, a), c), axis=1)


def product(frame, v):
    return np.einsum("nij,nj->ni", frame, v)


def polar(anchors, groups, heavy, scale):
    # Accumulate the 3x3 blocks of B^T A without a dense edge-by-coordinate matrix.
    dist = np.array(groups)
    i, j = dist[:, :2].astype(int).T
    ii, jj = np.searchsorted(heavy, [i, j])
    a, b = tr.unit(anchors[:, i] - anchors[:, j])
    cross = b[:, :, None] * a[:, None, :] * dist[:, 2, None, None] ** 2
    n = len(heavy)
    op = np.zeros((n, n, 3, 3))
    for u, sgn in [(ii, 1), (jj, -1)]:
        for v, sgnv in [(ii, 1), (jj, -1)]:
            np.add.at(op, (u, v), sgn * sgnv * cross / (scale[u] * scale[v])[:, :, None])
    m = op.transpose(0, 2, 1, 3).reshape(3 * n, 3 * n)
    m += 0.005 * np.eye(len(m))
    u, s, vt = np.linalg.svd(m, full_matrices=False)
    return u @ vt, s


class Local(tr.Transport):
    def __init__(self, anchors, p, h, mass, bonds):
        super().__init__(anchors, p, h, mass)
        self.anchors = anchors
        self.heavy = np.flatnonzero(mass > 2)
        self.scale = np.sqrt(mass[self.heavy, None] / 12.0)
        edges, near = graph_edges(self.heavy, bonds)
        self.fixed = frames(anchors, p, near)
        self.q, self.sigma = polar(anchors, edges, self.heavy, self.scale)
        a, b = [self.local(x) for x in anchors]
        self.rot = tr.align(a, b)

    def local(self, x):
        return product(basis(x, self.fixed), x[self.h] - x[self.p])

    def apply(self, x, s):
        assert s in (-1, 1)
        a, b = self.anchors[::s]
        u = self.heavy
        y = np.empty_like(x)
        q = self.q if s == 1 else self.q.T
        r = self.rot if s == 1 else self.rot.transpose(0, 2, 1)
        d = ((x[u] - a[u]) * self.scale).ravel()
        y[u] = b[u] + (q @ d).reshape(-1, 3) / self.scale
        local = product(r, self.local(x))
        y[self.h] = y[self.p] + product(basis(y, self.fixed).transpose(0, 2, 1), local)
        return y
