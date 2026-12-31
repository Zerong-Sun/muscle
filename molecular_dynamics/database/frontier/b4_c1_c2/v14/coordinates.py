"""Backbone interpolation by peptide units, Z-matrix reconstruction and joint projection."""

from itertools import combinations
from pathlib import Path

import numpy as np
from scipy.optimize import minimize
from scipy.spatial import cKDTree
from scipy.spatial.transform import Rotation

HERE = Path(__file__).resolve().parent
FRONTIER = HERE.parents[1]
FAMILY = HERE.parent
V9 = FAMILY / "v9/results/2026-12-30/V9"
OUT = HERE / "results/2026-12-31/V14"
PDB = FRONTIER / "internal/data/1kwgA03.pdb"
BONDS = PDB.with_suffix(".bonds")
LINES = [line for line in PDB.read_text().splitlines() if line.startswith("ATOM")]
HEAVY = np.array([line[76:78].strip() != "H" for line in LINES])
BOND = np.loadtxt(BONDS, dtype=int)
HBOND = BOND[HEAVY[BOND].all(axis=1)]
NATOM = len(LINES)
ROWS = {}
for k, line in enumerate(LINES):
    ROWS.setdefault(line[22:26], {})[line[12:16].strip()] = k
RES = list(ROWS.values())
N, CA, C, OXYGEN = np.array([[g[a] for a in ("N", "CA", "C", "O")] for g in RES]).T
PEPTIDE = np.column_stack([C[:-1], N[1:]])
CHIRAL = np.array([[g[a] for a in ("N", "CA", "C", "CB")] for g in RES if "CB" in g])
EXTRA = np.array([[g[a] for a in ("CA", "CB", "OG1", "CG2")] for g in RES if "OG1" in g])
REF = np.array([[float(line[k : k + 8]) for k in (30, 38, 46)] for line in LINES]) / 10
ADJ = [set() for _ in LINES]
for i, j in BOND:
    ADJ[i].add(j)
    ADJ[j].add(i)
ANGLES = np.array(sorted(set(p for row in ADJ for p in combinations(sorted(row), 2))))
PLANE = np.array(
    [(r["CA"], s["CA"]) for r, s in zip(RES[:-1], RES[1:], strict=True)]
    + [(r["O"], s["CA"]) for r, s in zip(RES[:-1], RES[1:], strict=True)]
    + [
        (r[key], s["HN"])
        for r, s in zip(RES[:-1], RES[1:], strict=True)
        if "HN" in s
        for key in ("CA", "O")
    ]
)
EXCLUDED = np.eye(NATOM, dtype=bool)
for edges in (BOND, ANGLES):
    i, j = edges.T
    EXCLUDED[i, j] = EXCLUDED[j, i] = True
assert len(PEPTIDE) == 49 and len(CHIRAL) == 44 and all(j in ADJ[i] for i, j in PEPTIDE)


def volume(x, ids=CHIRAL):
    n, a, b, h = ids.T
    return np.sum(
        np.cross(x[..., n, :] - x[..., a, :], x[..., b, :] - x[..., a, :])
        * (x[..., h, :] - x[..., a, :]),
        axis=-1,
    )


HAND = np.sign(volume(REF))


def norm(x):
    return np.linalg.norm(x, axis=-1)


def unit(x):
    d = norm(x)
    if np.any(d < 1e-10):
        raise ValueError("Singular coordinate frame")
    return x / d[..., None]


def basis(p, q, r):
    e = unit(q - p)
    n = unit(np.cross(e, r - p))
    return np.stack([e, np.cross(n, e), n], axis=-1)


def tree():
    """Choose three already-built references for every nonbackbone atom."""
    built = set(np.r_[N, CA, C])
    triples = {}
    for k, r in enumerate(RES):
        if "CB" in r:
            triples[r["CB"]] = (r["CA"], r["N"], r["C"])
        triples[r["O"]] = (r["C"], r["CA"], N[k + 1] if k + 1 < len(RES) else r["N"])
        if k > 0 and "HN" in r:
            triples[r["HN"]] = (r["N"], C[k - 1], r["CA"])
    built.update(triples)
    while len(built) < NATOM:
        before = len(built)
        # Prefer heavy atoms as references, keeping H atom placement downstream.
        for atom in sorted(set(range(NATOM)) - built, key=lambda i: (not HEAVY[i], i)):
            options = []
            for p in sorted(ADJ[atom] & built):
                for q in sorted(ADJ[p] & built):
                    for r in sorted(((ADJ[q] | ADJ[p]) & built) - {p, q}):
                        options.append(
                            (not HEAVY[p], not HEAVY[q], not HEAVY[r], r not in ADJ[q], p, q, r)
                        )
            if options:
                triples[atom] = min(options)[-3:]
                built.add(atom)
        if len(built) == before:
            raise RuntimeError("Disconnected atom in Z-matrix")
    return [(k, *v) for k, v in triples.items()]


ZMAT = tree()


def polar(x, i, p, q, r):
    bond = x[:, i] - x[:, p]
    d = norm(bond)
    y = np.einsum("ni,nij->nj", bond, basis(x[:, p], x[:, q], x[:, r]))
    return d, np.arccos(np.clip(y[:, 0] / d, -1, 1)), np.arctan2(y[:, 2], y[:, 1])


def internal(conditions):
    """Batch-build four knots per path, with a local rotation per C-alpha chord."""
    a, b = conditions.astype(float).transpose(1, 0, 2, 3)
    t = np.tile(np.arange(1, 5) / 4, len(a))
    a, b = a.repeat(4, axis=0), b.repeat(4, axis=0)
    out = np.full_like(a, np.nan)
    blend = t[:, None, None]
    out[:, CA] = (1 - blend) * a[:, CA] + blend * b[:, CA]
    for j in range(len(CA) - 1):
        lo, hi = CA[j : j + 2]
        ids = [C[j], N[j + 1]]
        if j == 0:
            ids.append(N[0])
        if j == len(CA) - 2:
            ids.append(C[-1])
        A = basis(a[:, lo], a[:, hi], a[:, C[j]])
        B = basis(b[:, lo], b[:, hi], b[:, C[j]])
        omega = Rotation.from_matrix(B @ A.swapaxes(1, 2)).as_rotvec()
        F = Rotation.from_rotvec(t[:, None] * omega).as_matrix() @ A
        p = (a[:, ids] - a[:, lo : lo + 1]) @ A
        q = (b[:, ids] - b[:, lo : lo + 1]) @ B
        out[:, ids] = out[:, lo : lo + 1] + ((1 - blend) * p + blend * q) @ F.swapaxes(1, 2)
    for i, p, q, r in ZMAT:
        d, theta, phi = polar(a, i, p, q, r)
        length, angle, turn = polar(b, i, p, q, r)
        d += t * np.clip(length - d, -0.005, 0.005)
        theta += t * np.clip(angle - theta, -0.15, 0.15)
        phi += t * ((turn - phi + np.pi) % (2 * np.pi) - np.pi)
        vec = d[:, None] * np.stack(
            [np.cos(theta), np.sin(theta) * np.cos(phi), np.sin(theta) * np.sin(phi)], axis=1
        )
        F = basis(out[:, p], out[:, q], out[:, r])
        out[:, i] = out[:, p] + np.einsum("nij,nj->ni", F, vec)
    assert np.isfinite(out).all()
    return np.concatenate([conditions[:, :1], out.reshape(-1, 4, NATOM, 3)], axis=1)


def neighborhood(x, radius):
    close = cKDTree(x).query_pairs(radius, output_type="ndarray")
    return close[~EXCLUDED[close[:, 0], close[:, 1]]].T


def scatter(ids, vec):
    return np.column_stack([np.bincount(ids, v, minlength=NATOM) for v in vec.T])


class Projection:
    """Quadratic distance, contact, orientation and anchor terms with analytic gradients."""

    def __init__(self, sources):
        self.i, self.j = np.vstack((BOND, ANGLES, PLANE)).T
        self.weight = np.repeat([1.0, 0.35, 0.40], [len(BOND), len(ANGLES), len(PLANE)])
        self.rest = norm(sources[:, self.i] - sources[:, self.j]).mean(0)
        self.anchor = np.full((NATOM, 1), 0.001)
        self.anchor[CA] = 0.035

    def objective(self, x, seed):
        x = x.reshape(NATOM, 3)
        delta = x - seed
        grad = self.anchor * delta
        loss = np.sum(delta * grad)
        a, b = neighborhood(x, 0.24)
        n = HEAVY[a].astype(int) + HEAVY[b]
        cutoff = np.choose(n, [0.12, 0.16, 0.24])
        i, j = np.r_[self.i, a], np.r_[self.j, b]
        vec = x[i] - x[j]
        length = norm(vec)
        diff = length[: len(self.i)] - self.rest
        diff = np.r_[diff, np.minimum(length[len(self.i) :] - cutoff, 0)]
        weighted = diff * np.r_[self.weight, np.where(n == 2, 1.0, 0.2)]
        loss += weighted @ diff
        pair = vec * (weighted / np.maximum(length, 1.0e-12))[:, None]
        grad += scatter(i, pair) - scatter(j, pair)
        n, a, b, h = CHIRAL.T
        u, v, w = x[n] - x[a], x[b] - x[a], x[h] - x[a]
        vw = np.cross(v, w)
        penalty = np.minimum(np.sum(u * vw, axis=-1) * HAND - 0.0018, 0)
        scale = (HAND * penalty * 45**2)[:, None]
        loss += 45**2 * (penalty @ penalty)
        gn, gb, gh = scale * vw, scale * np.cross(w, u), scale * np.cross(u, v)
        grad[n] += gn
        grad[b] += gb
        grad[h] += gh
        grad[a] -= gn + gb + gh
        return 0.5 * loss, grad.ravel()

    def solve(self, seed):
        result = minimize(
            self.objective,
            seed.ravel(),
            args=(seed,),
            jac=True,
            method="L-BFGS-B",
            options=dict(maxiter=180, gtol=0.0001, ftol=1e-11),
        )
        return result.x.reshape(seed.shape), dict(
            iterations=int(result.nit),
            calls=int(result.nfev),
            converged=bool(result.success),
            message=str(result.message),
            loss=float(result.fun),
            max_abs_gradient=float(abs(result.jac).max()),
        )
