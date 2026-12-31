"""Coupled rotations of a rooted bridge tree, including chi axes and cap hydrogens."""

import sys
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree
from scipy.spatial.distance import cdist
from scipy.spatial.transform import Rotation

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path[:0] = [str(ROOT / p) for p in ("v18", "v11")]
import backbone18 as b  # noqa: E402

SEED = 2026123122
SCALES = (0.5, 0.7, 0.9, 1.1)
ALLOWED = {
    "CA": {"CB"},
    "CB": {"OG", "OG1", "CG", "CG1", "CG2", "SG"},
    "CG": {"CD", "CD1", "CD2", "SD"},
    "CG1": {"CD", "CD1"},
    "CD": {"CE", "NE"},
    "SD": {"CE"},
    "CE": {"NZ"},
    "CZ": {"OH"},
    "CY": {"CAY"},
    "NT": {"CAT"},
}
RADIUS = {"C": 0.160, "O": 0.141, "N": 0.148, "S": 0.175}


def component(graph, a, d):
    stack = [d]
    seen = {d}
    for u in stack:
        for v in graph[u]:
            if u == d and v == a or v in seen:
                continue
            seen.add(v)
            stack.append(v)
    if a in seen:
        return None
    mask = np.zeros(len(graph), bool)
    mask[stack] = True
    return mask


def axes(graph, base, names, heavy):
    axes = [tuple(pair) for pair in base]
    kinds = ["backbone"] * len(base)
    for i, name in enumerate(names):
        for j in sorted(graph[i]):
            if names[j] not in ALLOWED.get(name, ()):
                continue
            mask = component(graph, i, j)
            if mask is None or mask.sum() < 2:
                continue
            axes.append((i, j))
            kinds.append("terminal" if heavy[mask].sum() == 1 else "chi")
    masks = np.stack([component(graph, *edge) for edge in axes])
    return np.array(axes, int), np.array(kinds), masks


def topology(masks):
    """Every atom belongs to its smallest distal branch. Parent indices are one-based."""
    n = len(masks)
    sizes = masks.sum(1)
    overlap = masks.astype(np.int32) @ masks.T.astype(np.int32)
    assert np.all((overlap == 0) | (overlap == np.minimum.outer(sizes, sizes)))
    assert len(np.unique(masks, axis=0)) == n
    inside = overlap == sizes[:, None]
    np.fill_diagonal(inside, False)
    parents = np.where(inside.any(1), np.where(inside, sizes[None, :], np.inf).argmin(1) + 1, 0)
    owner = np.where(masks.any(0), np.where(masks, sizes[:, None], np.inf).argmin(0) + 1, 0)
    jumps = []
    parent = np.r_[0, parents]
    while parent.any():
        child = np.flatnonzero(parent)
        jumps.append((child, parent[child]))
        parent = parent[parent]
        assert len(jumps) < 20
    return owner, jumps


class Joint:
    def __init__(self):
        self.base = b.Chain()
        self.x = self.base.x
        self.ca = self.base.ca
        self.nbb = len(self.base.pairs)
        rows = [
            s
            for s in b.DATA.with_suffix(".pdb").read_text().splitlines()
            if s.startswith(("ATOM", "HETATM"))
        ]
        self.names = [row[12:16].strip() for row in rows]
        self.labels = [
            f"{i}.{row[17:21].strip()}{row[22:26].strip()}.{name}"
            for i, (row, name) in enumerate(zip(rows, self.names, strict=True))
        ]
        graph = [set() for _ in self.x]
        for i, j in self.base.bonds:
            graph[i].add(j)
            graph[j].add(i)
        self.pairs, self.kind, self.masks = axes(
            graph, self.base.pairs, self.names, self.base.heavy
        )
        self.owner, self.jumps = topology(self.masks)
        self.n = len(self.pairs)
        a, d = self.pairs.T
        self.axis = self.x[d] - self.x[a]
        self.axis /= b.length(self.axis)[:, None]
        self.b0 = self.base.dist(self.x, self.base.bonds)
        # Exclude interactions across one to three covalent bonds from the severe H check.
        non14 = self.base.allow.copy()
        for i, neigh in enumerate(graph):
            non14[i] = self.base.allow[list(neigh)].all(0) & self.base.allow[i]
        self.non14 = non14
        elements = [row[76:78].strip() for row in rows]
        rad = np.array(
            [
                RADIUS[e]
                if e != "H"
                else (0.055 if elements[next(iter(graph[k]))] in ("N", "O") else 0.094)
                for k, e in enumerate(elements)
            ]
        )
        both = np.logical_and.outer(self.base.heavy, self.base.heavy)
        self.cut = np.where(
            non14,
            np.minimum(rad[:, None] + rad[None, :], cdist(self.x, self.x)),
            np.where(self.base.allow & both, 0.245, 0),
        )
        self.bound = np.select([self.kind == "backbone", self.kind == "chi"], [0.42, 1.20], 1.0)
        self.reg = np.select([self.kind == "backbone", self.kind == "chi"], [1.0, 0.08], 0.05)

    def prior(self, block):
        rng = np.random.default_rng(SEED + block)
        sigma = np.select([self.kind == "backbone", self.kind == "chi"], [0.065, 0.15], 0.25)
        return rng.standard_normal(self.n) * sigma

    def map(self, theta):
        rot = Rotation.from_rotvec(theta[:, None] * self.axis).as_matrix()
        pivots = self.x[self.pairs[:, 0]]
        m = np.repeat(np.eye(4)[None], self.n + 1, axis=0)
        m[1:, :3, :3] = rot
        m[1:, :3, 3] = pivots - np.einsum("nij,nj->ni", rot, pivots)
        for child, parent in self.jumps:
            m[child] = m[parent] @ m[child]
        return np.einsum("nij,nj->ni", m[self.owner, :3, :3], self.x) + m[self.owner, :3, 3]

    def adjoint(self, x, g):
        # Doubling sums the total force and torque over all descendants of an axis.
        a, d = self.pairs.T
        u = x[d] - x[a]
        u /= b.length(u)[:, None]
        values = np.hstack((g, np.cross(x, g)))
        total = np.stack(
            [np.bincount(self.owner, v, minlength=self.n + 1) for v in values.T], axis=1
        )
        for child, parent in self.jumps:
            np.add.at(total, parent, total[child])
        wrench = total[1:, 3:] - np.cross(x[a], total[1:, :3])
        return np.einsum("ni,ni->n", wrench, u)

    def interaction(self, x, scale, endpoint):
        i, j = cKDTree(x).query_pairs(0.351, output_type="ndarray").T
        dist = b.length(x[i] - x[j])
        deficit = self.cut[i, j] - dist
        take = deficit > 0
        i, j, delta = i[take], j[take], deficit[take]
        weight = 700.0
        loss = 0.5 * weight * np.sum(delta**2 * (1 + (delta / 0.030) ** 2))
        force = -weight * delta * (1 + 2 * (delta / 0.030) ** 2)
        if endpoint:
            base = self.base
            t = np.vstack((base.targets, base.native))
            i = np.r_[i, t[:, 0]]
            j = np.r_[j, t[:, 1]]
            err = base.dist(x, t) - np.r_[base.start + scale * (base.goal - base.start), base.n0]
            w = np.repeat([120.0, 6.0, 0.7], [3, len(base.targets) - 3, len(base.native)])
            loss += 0.5 * (w * err) @ err
            force = np.r_[force, w * err]
        vec = x[i] - x[j]
        df = (force / np.maximum(b.length(vec), 1.0e-12))[:, None] * vec
        g = np.zeros_like(x)
        np.add.at(g, i, df)
        np.add.at(g, j, -df)
        return loss, g

    def loss(self, theta, scale, prior):
        value = 0.5 * self.reg @ ((theta - prior) ** 2)
        gradient = self.reg * (theta - prior)
        for time, weight in ((1.0, 1.0), (0.75, 0.35), (0.5, 0.35)):
            x = self.map(time * theta)
            loss, g = self.interaction(x, scale, time == 1.0)
            value += weight * loss
            gradient += time * weight * self.adjoint(x, g)
        return value, gradient

    def check(self, x):
        result = self.base.check(x)
        i, j = cKDTree(x).query_pairs(0.36, output_type="ndarray").T
        take = self.non14[i, j]
        i, j = i[take], j[take]
        distances = b.length(x[i] - x[j])
        nh = (~self.base.heavy[i]).astype(int) + (~self.base.heavy[j]).astype(int)
        hbad = (nh == 1) & (distances < 0.135)
        hhbad = (nh == 2) & (distances < 0.105)
        bond = np.max(abs(self.base.dist(x, self.base.bonds) - self.b0))
        k = distances.argmin()
        return dict(
            **{key: v for key, v in result.items() if key != "ok"},
            old_ok=result["ok"],
            h_heavy=int(hbad.sum()),
            h_h=int(hhbad.sum()),
            nearest_nm=float(distances[k]),
            nearest=[self.labels[i[k]], self.labels[j[k]]],
            bond_error_nm=float(bond),
            ok=bool(result["ok"] and not hbad.any() and not hhbad.any() and bond <= 5.0e-10),
        )
