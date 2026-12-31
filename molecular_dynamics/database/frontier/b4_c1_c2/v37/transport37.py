"""Transport continuous positions on a product of hydrogen constraint spheres."""

import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent / v) for v in ("v30", "v27", "v31")]
import field30 as f  # noqa: E402

ROOT = HERE.parent
TIMES = (1, 4, 16, 64, 500)


def inputs(name):
    _, ca, pairs = f.geometry(name)
    bank = {}
    digest = None
    for i in range(8):
        src = ROOT / "v31/results" / name
        if name == "1ha8A00" and i >= 4:
            src = ROOT / "v35/checks/results"
        log = json.loads((src / "minimized.json").read_text())
        if digest is None:
            digest = log["system_sha256"]
        assert digest == log["system_sha256"]
        assert f.sha(src / "minimized.npz") == log["sha256"]
        with np.load(src / "minimized.npz") as z:
            x = z["starts"][z["ids"].tolist().index(i)]
            e = next(a["after_kj_mol"] for a in log["records"] if a["id"] == i)
        with np.load(src / "deep.npz") as z:
            k = z["ids"].tolist().index(i)
            ends = z["ends"][k * 2 : k * 2 + 2]
        bank[i] = (int(f.label(f.distances(x[ca], pairs))), e, x, ends)
    gap, i, j = min(
        (abs(x[1] - y[1]), i, j)
        for i, x in bank.items()
        for j, y in bank.items()
        if x[0] == 1 and y[0] == -1
    )
    return (
        ca,
        pairs,
        digest,
        gap,
        [i, j],
        np.array([bank[k][2] for k in (i, j)]),
        np.array([bank[k][3] for k in (i, j)]),
    )


def unit(v):
    return v / np.linalg.norm(v, axis=-1, keepdims=True)


def align(v, w):
    a, b = unit(v), unit(w)
    t = np.cross(a, b)
    c = (a * b).sum(-1)
    if c.min() < -1 + 1e-8:
        raise ValueError("antiparallel axes")
    k = np.cross(t[:, None, :], np.eye(3)).transpose(0, 2, 1)
    return np.eye(3) + k + (k @ k) / (1 + c[:, None, None])


class Transport:
    def __init__(self, anchors, heavy, h, mass):
        self.h = h
        self.p = heavy
        self.mass = mass
        a, b = anchors
        self.delta = b - a
        self.rot = align(a[h] - a[heavy], b[h] - b[heavy])
        assert len(set(h)) == len(h) and not set(h) & set(heavy)
        self.groups = []
        _, starts, counts = np.unique(heavy, return_counts=True, return_index=True)
        assert np.all(np.diff(heavy) >= 0)
        for n in set(counts):
            if n > 1:
                self.groups.append(starts[counts == n, None] + np.arange(n))

    def apply(self, x, s):
        assert s in (-1, 1)
        y = x + s * self.delta
        r = self.rot if s == 1 else self.rot.transpose(0, 2, 1)
        y[self.h] = y[self.p] + np.einsum("nij,nj->ni", r, x[self.h] - x[self.p])
        return y

    def metric(self, x):
        # Single-hydrogen determinants are constant and cancel in the ratio.
        u = unit(x[self.h] - x[self.p])
        total = 0.0
        for idx in self.groups:
            v = u[idx]
            g = (v @ v.transpose(0, 2, 1)) / self.mass[self.p[idx[:, 0]], None, None] + np.eye(
                idx.shape[1]
            ) / self.mass[self.h[idx]][:, None, :]
            sign, value = np.linalg.slogdet(g)
            assert (sign == 1).all()
            total += value.sum()
        return float(total / 2)


def random(name, k, trial):
    rng = np.random.default_rng([2026123137, f.DOMAINS.index(name), k, trial])
    return int(rng.integers(1, 2147483647)), rng.random(len(TIMES))
