"""Independent geometry and per-replica score. Only called after every MD worker finishes."""

import subprocess
import sys
from pathlib import Path
from time import perf_counter

import numpy as np
import run31 as r
from scipy.spatial import cKDTree


def dist(x, pairs):
    i, j = pairs.T
    return np.linalg.norm(x[..., i, :] - x[..., j, :], axis=-1)


def states(x, pairs):
    d = dist(x, pairs)
    return (d >= 0.83).all(-1).astype(int) - (d < 0.77).all(-1).astype(int)


def triple(x, hands):
    a, b, c, d = x[hands.T]
    return np.einsum("ij,ij->i", np.cross(b - a, c - a), d - a)


class Geometry:
    def __init__(self, d):
        with np.load(r.source(d)) as f:
            self.ca = f["ca"]
            self.ref = f["x0"].astype(float)
        lines = [
            s
            for s in (r.RAW / (d + ".pdb")).read_text().splitlines()
            if s.startswith(("ATOM", "HETATM"))
        ]
        assert len(lines) == len(self.ref)
        elem = np.array([s[76:78].strip() for s in lines])
        heavy = elem != "H"
        self.indices = np.flatnonzero(heavy)
        bonds = np.loadtxt(r.RAW / (d + ".bonds"), int)
        self.edges = bonds[heavy[bonds].all(1)]
        self.sulfur = (elem[self.edges] == "S").sum(1)
        self.lo = np.where(self.sulfur == 2, 0.17, 0.095)
        self.hi = np.choose(self.sulfur, [0.19, 0.21, 0.24])
        graph = [set() for _ in lines]
        for i, j in bonds:
            graph[i].add(j)
            graph[j].add(i)
        self.near = [
            {i}.union(neighbors, *(graph[j] for j in neighbors))
            for i, neighbors in enumerate(graph)
        ]
        residues = {}
        for i in range(6, len(lines) - 6):
            s = lines[i]
            residues.setdefault(s[22:26], {})[s[12:16].strip()] = i
        rs = list(residues.values())
        np.testing.assert_array_equal(self.ca, [a["CA"] for a in rs])
        self.pep = np.array([[a["C"], b["N"]] for a, b in zip(rs[:-1], rs[1:], strict=True)])
        self.hands = np.array(
            [[a["CA"], a["N"], a["C"], a[k]] for a in rs if "CB" in a for k in ("CB", "HA")]
        )
        self.sign = triple(self.ref, self.hands)
        self.other = np.column_stack(np.triu_indices(len(rs), 3))
        self.native = (np.diff(self.other, axis=1).ravel() >= 4) & (
            dist(self.ref[self.ca], self.other) < 0.77
        )
        assert self.native.any()

    def gate(self, x):
        if not np.isfinite(x).all():
            return False
        lengths = dist(x, self.edges)
        pep = dist(x, self.pep)
        pairs = self.indices[cKDTree(x[self.indices]).query_pairs(0.18, output_type="ndarray")]
        return bool(
            (lengths >= self.lo).all()
            and (lengths <= self.hi).all()
            and pep.min() >= 0.115
            and pep.max() <= 0.155
            and (self.sign * triple(x, self.hands) > 0).all()
            and all(j in self.near[i] or np.linalg.norm(x[i] - x[j]) >= 0.18 for i, j in pairs)
        )

    def backbone(self, x):
        adj = np.linalg.norm(np.diff(x, axis=-2), axis=-1)
        other = dist(x, self.other)
        keep = (other[:, -1, self.native] <= 0.95).mean(-1)
        return bool(
            adj.min() >= 0.28 and adj.max() <= 0.44 and other.min() >= 0.25 and keep.min() >= 0.70
        ), float(keep.min())


def contact_pairs(n, pairs):
    i, j = np.triu_indices(n, 4)
    ok = ~np.isin(i, pairs) & ~np.isin(j, pairs)
    return np.column_stack((i[ok], j[ok]))


def axis(x, pairs, other):
    flags = states(x, pairs)
    count = [int((flags == s).sum()) for s in (-1, 1)]
    if not all(count):
        return count, None
    closed, opened = [(dist(x[flags == s], other) < 0.8).mean(0) for s in (-1, 1)]
    delta = opened - closed
    if not delta @ delta > 0:
        return count, None
    return count, (closed, delta / (delta @ delta))


def project(x, pairs, coeff, direction):
    if coeff is None:
        return None
    z = ((dist(x, pairs) < 0.8) - coeff[0]) @ coeff[1]
    return float((z if direction == 1 else 1 - z).min())


def load_held(d):
    expected = {
        Path(name).stem: sha
        for sha, name in (
            s.split() for s in (r.HERE.parent / "v25/sources.sha256").read_text().splitlines()
        )
    }
    path = r.RAW / (d + ".npz")
    assert r.digest(path) == expected[d]
    with np.load(path) as z:
        held = z["refs"][2:].astype(float)
    assert held.shape[:2] == (3, 400)
    return held


def score(out, arm):
    d = out.name
    g = Geometry(d)
    plan = r.read(out / "plan.json")
    assert plan == r.plan(d)
    pairs = np.asarray(plan["pairs"]) - 1
    other = contact_pairs(len(g.ca), pairs)
    models = [axis(x, pairs, other) for x in load_held(d)]
    support = all(model is not None for _, model in models)
    mini = r.read(out / "minimized.json")
    log = r.read(out / (arm + ".json"))
    assert log["trajectories"] == r.digest(out / (arm + ".npz"))
    assert log["minimized"] == mini["sha256"] == r.digest(out / "minimized.npz")
    with np.load(out / "minimized.npz") as z:
        a = z["reference"]
        source = (
            dict(zip(z["ids"], z["starts"], strict=True))
            if arm == "deep"
            else {i: a for i in range(8)}
        )
    if arm == "deep":
        with np.load(r.V29 / d / "pool.npz") as z:
            raw = z["starts"]
    with np.load(out / (arm + ".npz")) as z:
        ids = z["ids"].tolist()
        assert ids == list(source)
        paths, ends = z["paths"], z["ends"]
        np.testing.assert_array_equal(z["target"], np.where(np.asarray(ids) < 4, 1, -1))
        assert paths.shape == (len(ids) * 2, 6, len(g.ca), 3)
        assert (
            np.isfinite(paths).all() and np.isfinite(ends).all() and np.isfinite(z["thermo"]).all()
        )
        np.testing.assert_array_equal(paths[:, -1], ends[:, g.ca])
    rows = []
    for k, i in enumerate(ids):
        t = 1 if i < 4 else -1
        x = paths[k * 2 : k * 2 + 2]
        np.testing.assert_allclose(
            x[:, 0], np.broadcast_to(source[i][g.ca], x[:, 0].shape), atol=1e-5, rtol=0
        )
        initial = g.gate(source[i])
        end = all(g.gate(y) for y in ends[k * 2 : k * 2 + 2])
        backbone, keep = g.backbone(x)
        flags = states(x, pairs)
        sustained = bool((flags[:, -3:] == t).all())
        valid = initial and end and backbone
        local = valid and sustained
        projection = [project(x[:, -3:], other, m, t) for _, m in models]
        passed = [bool(local and v is not None and v >= 0.5) for v in projection]
        rows.append(
            dict(
                id=i,
                target=t,
                physical=valid,
                initial_ok=initial,
                end_ok=end,
                backbone_ok=backbone,
                native=keep,
                raw_state=int(states((g.ref if arm == "direct" else raw[i])[g.ca], pairs)),
                start_state=int(states(source[i][g.ca], pairs)),
                traces=["".join({1: "O", 0: "I", -1: "C"}[s] for s in row) for row in flags],
                sustained=sustained,
                local=local,
                projection=projection,
                passed=passed,
                strict=bool(support and all(passed)),
            )
        )
    return dict(
        domain=d,
        arm=arm,
        plan=log["plan"],
        trajectories=log["trajectories"],
        a_state=int(states(g.ref[g.ca], pairs)),
        min_a_state=int(states(a[g.ca], pairs)),
        contact_count=len(other),
        disulfides=int((g.sulfur == 2).sum()),
        reference_counts=[n for n, _ in models],
        supported=support,
        rows=rows,
    )


def run(root):
    assert all((root / d / "md-clock.json").exists() for d in r.DOMAINS)
    times = {}
    for d in r.DOMAINS:
        times[d] = {}
        for arm in ("deep", "direct"):
            start = perf_counter()
            subprocess.run(
                [sys.executable, "-B", str(r.HERE / "score31.py"), str(root / d), arm], check=True
            )
            times[d][arm] = perf_counter() - start
    r.save(root / "score-clock.json", times)


if __name__ == "__main__":
    base = Path(sys.argv[1]).resolve()
    if len(sys.argv) == 2:
        run(base)
    else:
        which = sys.argv[2]
        assert all((base.parent / d / "md-clock.json").exists() for d in r.DOMAINS)
        r.save(base / (which + "-score.json"), score(base, which))
