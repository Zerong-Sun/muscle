"""Internal-coordinate path from one intact structure. No endpoint coordinates."""

import json
import sys
from pathlib import Path
from time import perf_counter

import numpy as np
from scipy.optimize import minimize
from scipy.spatial import cKDTree
from scipy.spatial.transform import Rotation

HERE = Path(__file__).resolve().parent
F = HERE.parents[1]
A = F / "b2/v1/inputs/1gcyA02.npz"
DATA = F / "internal/data/1gcyA02"
EDGES = HERE.parent / "v11/results/1gcyA02/edges.json"
SEED = 2026123118


def length(x):
    return np.linalg.norm(x, axis=-1)


def sign(x, ids):
    a, b, c, d = x[ids.T]
    return np.einsum("ij,ij->i", np.cross(b - a, c - a), d - a)


class Chain:
    def __init__(self):
        with np.load(A) as f:
            self.ca = f["ca"]
            self.x = f["x0"].astype(float)
        n = len(self.x)
        lines = [
            line
            for line in DATA.with_suffix(".pdb").read_text().splitlines()
            if line.startswith(("ATOM", "HETATM"))
        ]
        self.heavy = np.array([line[76:78].strip() != "H" for line in lines])
        self.bonds = np.loadtxt(DATA.with_suffix(".bonds"), int)
        g = [set() for _ in range(n)]
        for i, j in self.bonds:
            g[i].add(j)
            g[j].add(i)
        self.allow = np.ones((n, n), bool)
        for i in range(n):
            self.allow[i, list({i}.union(g[i], *(g[j] for j in g[i])))] = False
        self.heavybonds = self.bonds[self.heavy[self.bonds].all(1)]
        residues = {}
        for i in range(6, n - 6):
            row = lines[i]
            residues.setdefault(row[22:26], {})[row[12:16].strip()] = i
        rs = list(residues.values())
        assert list(self.ca) == [r["CA"] for r in rs]
        self.pep = np.array([[r["C"], s["N"]] for r, s in zip(rs[:-1], rs[1:], strict=True)])
        self.hands = np.array(
            [[r["CA"], r["N"], r["C"], r[name]] for r in rs if "CB" in r for name in ("CB", "HA")]
        )
        self.refsign = sign(self.x, self.hands)
        assert (self.refsign[::2] * self.refsign[1::2] < 0).all()
        # Distal connected components must be nested. Ring-closing axes are skipped.
        pairs = []
        desc = []
        for r in rs:
            for a, b in [(r["N"], r["CA"]), (r["CA"], r["C"])]:
                assert b in g[a]
                walk = [b]
                seen = {b}
                while walk:
                    u = walk.pop()
                    for v in g[u] - seen:
                        if u == b and v == a:
                            continue
                        seen.add(v)
                        walk.append(v)
                if a in seen:
                    continue
                mask = np.zeros(n, bool)
                mask[list(seen)] = True
                if desc:
                    assert not (mask & ~desc[-1]).any()
                desc.append(mask)
                pairs.append([a, b])
        self.depth = np.sum(desc, axis=0)
        self.pairs = np.array(pairs)
        a, b = self.pairs.T
        self.axis = self.x[b] - self.x[a]
        self.axis /= length(self.axis)[:, None]
        edges = json.loads(EDGES.read_text())
        self.targets = self.ca[np.array([[r["i"], r["j"]] for r in edges])]
        self.start = np.array([r["start"] for r in edges])
        self.goal = np.array([r["goal"] for r in edges])
        np.testing.assert_allclose(self.dist(self.x, self.targets), self.start, atol=1e-6)
        i, j = np.triu_indices(56, 4)
        native = self.ca[np.stack((i, j), axis=1)]
        self.native = native[self.dist(self.x, native) < 0.77]
        self.n0 = self.dist(self.x, self.native)
        self.hid = np.flatnonzero(self.heavy)

    def dist(self, x, ij):
        return length(x[ij[:, 0]] - x[ij[:, 1]])

    def mapping(self, angles):
        a, b = self.pairs.T
        rot = Rotation.from_rotvec(angles[:, None] * self.axis).as_matrix()
        shifts = self.x[a] - np.einsum("ijk,ik->ij", rot, self.x[a])
        m = np.repeat(np.eye(4)[None], len(a) + 1, axis=0)
        m[1:, :3, :3] = rot
        m[1:, :3, 3] = shifts
        # Inclusive parallel prefix product of reference-frame rigid transforms.
        width = 1
        while width < len(m):
            m[width:] = m[:-width] @ m[width:]
            width *= 2
        return np.einsum("ijk,ik->ij", m[self.depth, :3, :3], self.x) + m[self.depth, :3, 3]

    def pullback(self, x, g):
        a, b = self.pairs.T
        axis = x[b] - x[a]
        axis /= length(axis)[:, None]

        def subtree(u):
            totals = np.stack(
                [np.bincount(self.depth, weights=c, minlength=len(a) + 1) for c in u.T], axis=1
            )
            return np.cumsum(totals[::-1], axis=0)[-2::-1]

        tau = subtree(np.cross(x, g)) - np.cross(x[a], subtree(g))
        return np.einsum("ij,ij->i", axis, tau)

    def neighbors(self, x, r):
        i, j = self.hid[cKDTree(x[self.hid]).query_pairs(r, output_type="ndarray")].T
        return np.stack((i, j), axis=1)[self.allow[i, j]]

    def loss(self, theta, scale, prior):
        x = self.mapping(theta)
        near = self.neighbors(x, 0.245)
        ij = np.vstack([self.targets, self.native, near])
        i, j = ij.T
        vec = x[i] - x[j]
        d = length(vec)
        res = d - np.concatenate(
            [self.start + scale * (self.goal - self.start), self.n0, np.full(len(near), 0.245)]
        )
        weights = np.concatenate(
            [
                np.full(3, 120.0),
                np.full(len(self.targets) - 3, 6.0),
                np.full(len(self.native), 0.7),
                np.full(len(near), 500.0),
            ]
        )
        grad = (res * weights / np.maximum(d, 1e-9))[:, None] * vec
        g = np.zeros_like(x)
        np.add.at(g, i, grad)
        np.add.at(g, j, -grad)
        return 0.5 * (np.dot(res * weights, res) + np.sum((theta - prior) ** 2)), self.pullback(
            x, g
        ) + theta - prior

    def check(self, x):
        pep = self.dist(x, self.pep)
        h = self.dist(x, self.heavybonds)
        hand = int((sign(x, self.hands) * self.refsign <= 0).sum())
        clash = len(self.neighbors(x, 0.18))
        d = self.dist(x, self.targets[:3])
        return dict(
            min_nm=float(d.min()),
            max_nm=float(d.max()),
            flips=hand,
            clashes=clash,
            ok=bool(
                hand == clash == 0
                and pep.min() >= 0.115
                and pep.max() <= 0.155
                and h.min() >= 0.095
                and h.max() <= 0.19
            ),
        )


def generate(out):
    begin = perf_counter()
    chain = Chain()
    data = []
    angles = []
    paths = []
    for block in range(4):
        prior = np.random.default_rng(SEED + block).normal(0, 0.065, len(chain.axis))
        theta = np.zeros(len(prior))
        for slot, s in enumerate([0.45, 0.70, 0.95, 1.20]):
            result = minimize(
                chain.loss,
                theta,
                args=(s, prior),
                method="L-BFGS-B",
                jac=True,
                bounds=[(-0.42, 0.42)] * len(prior),
                options={"maxiter": 110, "ftol": 1e-9},
            )
            theta = result.x
            path = np.array([chain.mapping(t * theta) for t in np.linspace(0, 1, 5)])
            checks = [chain.check(x) for x in path]
            data.append(
                dict(
                    block=block,
                    slot=slot,
                    loss=float(result.fun),
                    iterations=int(result.nit),
                    converged=bool(result.success),
                    nodes=checks,
                )
            )
            angles.append(theta)
            paths.append(path)
    np.savez_compressed(
        out / "paths.npz", angles=angles, paths=paths, axes=chain.pairs, ca=chain.ca
    )
    (out / "geometry.json").write_text(
        json.dumps(dict(elapsed_s=perf_counter() - begin, candidates=data), indent=2) + "\n"
    )


if __name__ == "__main__":
    generate(Path(sys.argv[1]))
