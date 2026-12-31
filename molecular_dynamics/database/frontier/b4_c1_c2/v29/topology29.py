"""Full disulfide graph for exclusions and checks, cut tree for kinematics only."""

import json
import sys
from pathlib import Path

import numpy as np
from scipy.spatial.distance import cdist

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
F = ROOT.parent
DOMAINS = ("1e8rA00", "1ha8A00", "1kwgA03")
sys.path[:0] = [str(ROOT / name) for name in ("v26", "v22", "v25", "v18")]
import branched22 as tree  # noqa: E402


def pair_list(domain):
    info = json.loads((ROOT / "v25/results" / (domain + ".json")).read_text())
    return np.asarray(info["pairs"], int) - 1


def angles(x, triples):
    i, j, k = triples.T
    a = x[i] - x[j]
    d = x[k] - x[j]
    return np.degrees(np.arctan2(tree.b.length(np.cross(a, d)), np.sum(a * d, 1)))


def worst(x):
    return float(np.max(abs(x), initial=0.0))


class Protein(tree.b.Chain):
    def __init__(self, domain):
        assert domain in DOMAINS
        path = F / "internal/data" / domain
        with np.load(F / "b2/v1/inputs" / (domain + ".npz")) as f:
            self.ca = f["ca"]
            self.x = f["x0"].astype(float)
        rows = [
            line
            for line in path.with_suffix(".pdb").read_text().splitlines()
            if line.startswith(("ATOM", "HETATM"))
        ]
        n = len(rows)
        assert n == len(self.x)
        name = [r[12:16].strip() for r in rows]
        self.names = name
        self.labels = [
            f"{i}.{r[17:21].strip()}{r[22:26].strip()}.{name[i]}" for i, r in enumerate(rows)
        ]
        elements = np.array([r[76:78].strip() for r in rows])
        self.elements = elements
        self.heavy = elements != "H"
        self.hid = np.flatnonzero(self.heavy)
        self.bonds = np.loadtxt(path.with_suffix(".bonds"), int)
        self.graph = g = [set() for _ in rows]
        for i, j in self.bonds:
            g[i].add(j)
            g[j].add(i)
        self.allow = np.ones((n, n), bool)
        for i in range(n):
            self.allow[i, list({i}.union(g[i], *(g[j] for j in g[i])))] = False
        self.heavybonds = self.bonds[self.heavy[self.bonds].all(1)]
        sulfur = np.sum(elements[self.heavybonds] == "S", axis=1)
        self.lo = np.where(sulfur == 2, 0.17, 0.095)
        self.hi = np.choose(sulfur, [0.19, 0.21, 0.24])
        self.ss = self.heavybonds[sulfur == 2]
        residues = {}
        for i in range(6, n - 6):
            residues.setdefault(rows[i][22:26], {})[name[i]] = i
        rs = list(residues.values())
        np.testing.assert_array_equal(self.ca, [r["CA"] for r in rs])
        self.pep = np.array([[r["C"], s["N"]] for r, s in zip(rs[:-1], rs[1:], strict=True)])
        hands = [[r["CA"], r["N"], r["C"], r[key]] for r in rs if "CB" in r for key in ("CB", "HA")]
        for r in rs:
            res = rows[r["CA"]][17:21].strip()
            if res in ("ILE", "THR"):
                first = r["CG1" if res == "ILE" else "OG1"]
                hands.extend([[r["CB"], r["CA"], first, r[key]] for key in ("CG2", "HB")])
        self.hands = np.array(hands)
        self.refsign = tree.b.sign(self.x, self.hands)
        assert (self.refsign[::2] * self.refsign[1::2] < 0).all()
        self.local = pair_list(domain)
        self.targets = self.ca[self.local]
        i, j = np.triu_indices(len(self.ca), 4)
        all_pairs = self.ca[np.stack([i, j], 1)]
        self.native = all_pairs[self.dist(self.x, all_pairs) < 0.77]
        self.cut_graph = cg = [s.copy() for s in g]
        closure = []
        adjacent = []
        for i, j in self.ss:
            cg[i].remove(j)
            cg[j].remove(i)
            (a,) = cg[i]
            (b,) = cg[j]
            assert name[a] == name[b] == "CB"
            closure.extend([(i, j), (a, j), (i, b)])
            adjacent.extend([(a, i, j), (i, j, b)])
        self.adjacent = np.asarray(adjacent, int).reshape(-1, 3)
        self.closure = np.asarray(closure, int).reshape(-1, 2)
        self.ref_angles = angles(self.x, self.adjacent)
        self.ref_lengths = self.dist(self.x, self.closure)
        self.pairs = np.array(
            [
                (a, b)
                for r in rs
                for a, b in ((r["N"], r["CA"]), (r["CA"], r["C"]))
                if tree.component(cg, a, b) is not None
            ]
        )

    def check(self, x):
        heavy = self.dist(x, self.heavybonds)
        pep = self.dist(x, self.pep)
        flips = int(np.sum(tree.b.sign(x, self.hands) * self.refsign <= 0))
        clashes = len(self.neighbors(x, 0.18))
        bad = int(np.sum((heavy < self.lo) | (heavy > self.hi)))
        d = self.dist(x, self.targets)
        return dict(
            min_nm=float(d.min()),
            max_nm=float(d.max()),
            dist_nm=d.tolist(),
            flips=flips,
            clashes=clashes,
            heavy_bad=bad,
            pep_range=[float(pep.min()), float(pep.max())],
            ss_error_nm=worst(self.dist(x, self.closure)[::3] - self.ref_lengths[::3]),
            ss_angle_deg=worst(angles(x, self.adjacent) - self.ref_angles),
            ok=bool(flips == clashes == bad == 0 and pep.min() >= 0.115 and pep.max() <= 0.155),
        )


class Joint(tree.Joint):
    """V22 methods use the original graph; move masks alone use the cut graph."""

    def __init__(self, domain):
        self.base = b = Protein(domain)
        self.x, self.ca, self.nbb = b.x, b.ca, len(b.pairs)
        self.names, self.labels = b.names, b.labels
        self.pairs, self.kind, self.masks = tree.axes(b.cut_graph, b.pairs, self.names, b.heavy)
        self.owner, self.jumps = tree.topology(self.masks)
        self.n = len(self.pairs)
        i, j = self.pairs.T
        self.axis = self.x[j] - self.x[i]
        self.axis /= tree.b.length(self.axis)[:, None]
        self.b0 = b.dist(self.x, b.bonds)
        self.non14 = b.allow.copy()
        for i, near in enumerate(b.graph):
            self.non14[i] &= b.allow[list(near)].all(0)
        rad = np.array(
            [
                tree.RADIUS[e]
                if e != "H"
                else (0.055 if b.elements[next(iter(b.graph[k]))] in ("N", "O") else 0.094)
                for k, e in enumerate(b.elements)
            ]
        )
        both = np.logical_and.outer(b.heavy, b.heavy)
        self.cut = np.where(
            self.non14,
            np.minimum(rad[:, None] + rad[None, :], cdist(self.x, self.x)),
            np.where(b.allow & both, 0.245, 0.0),
        )
        self.bound = np.select([self.kind == "backbone", self.kind == "chi"], [0.42, 1.2], 1.0)
        self.reg = np.select([self.kind == "backbone", self.kind == "chi"], [1.0, 0.08], 0.05)
        i, j = b.closure.T
        self.moving = self.masks[:, i].astype(float) - self.masks[:, j]

    def check(self, x, exact=True):
        out = super().check(x)
        ok = out["old_ok"] and out["h_heavy"] == out["h_h"] == 0
        out["ok"] = bool(
            ok and (not exact or (out["bond_error_nm"] <= 5e-10 and out["ss_angle_deg"] <= 1e-6))
        )
        return out

    def residual(self, x):
        return self.base.dist(x, self.base.closure) - self.base.ref_lengths

    def jacobian(self, x):
        i, j = self.base.closure.T
        a, b = self.pairs.T
        axis = x[b] - x[a]
        axis /= tree.b.length(axis)[:, None]
        u = x[i] - x[j]
        u /= tree.b.length(u)[:, None]
        # dot(axis, (xi-origin) x u) = dot(axis,xi x u) - dot(axis x origin,u).
        return (self.moving * (axis @ np.cross(x[i], u).T - np.cross(axis, x[a]) @ u.T)).T

    def project(self, theta):
        out = theta.copy()
        if not len(self.base.ss):
            return out, 0
        for step in range(21):
            x = self.map(out)
            r = self.residual(x)
            if worst(r) < 1e-11 or step == 20:
                break
            free = np.ones(self.n, bool)
            mat = self.jacobian(x)
            for _ in range(8):
                move = np.zeros_like(out)
                move[free] = np.linalg.lstsq(mat[:, free], -r, rcond=1e-10)[0]
                blocked = (abs(out) > self.bound - 1e-10) & (move * out > 0)
                if not blocked.any():
                    break
                free[blocked] = False
            for factor in 2.0 ** (-np.arange(9)):
                trial = np.clip(out + factor * move, -self.bound, self.bound)
                check = self.residual(self.map(trial))
                if check @ check < r @ r:
                    out = trial
                    break
            else:
                break
        return out, step


def chain(domain):
    return Joint(domain)
