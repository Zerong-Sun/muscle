"""Constrained continuation using three collective distances or sixteen external observations."""

import os
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
SEED = 2026123070


def matrices(mode):
    idx = np.arange(214)
    lids = [np.isin(idx, part) for part in np.array_split(np.flatnonzero(LID), 2)]
    n = [np.isin(idx, part) for part in np.array_split(np.flatnonzero(NMP), 2)]
    if mode == "open":
        pairs = [(LID, LOOP), (NMP, LOOP), (LID, NMP)]
        signs = [1.0, -1.0, 0.0]
    else:
        assert mode == "conditional"
        anchors = [LOOP, (idx >= 64) & (idx < 75), (idx >= 174) & (idx < 185)]
        pairs = [(x, z) for x in lids + n for z in anchors] + [(x, y) for x in lids for y in n]
        signs = [1.0] * 6 + [-1.0] * 6 + [0.0] * 4
    return np.stack([x / x.sum() - y / y.sum() for x, y in pairs]), np.array(signs)


def distances(c, x):
    v = c @ x
    return np.linalg.norm(v, axis=1), (c[..., None] * unit(v)[:, None, :]).reshape(len(c), -1)


def profile(x, mode):
    c, phase = matrices(mode)
    d0, _ = distances(c, x)
    if mode == "open":
        return (
            c,
            phase,
            d0,
            d0
            * (
                1.0
                - np.array(
                    [
                        [0.43, 0.34, 0.48],
                        [0.49, 0.35, 0.50],
                        [0.45, 0.39, 0.505],
                        [0.48, 0.40, 0.52],
                    ]
                )
            ),
        )
    ref = HERE.parent / "v6/input/1AKE.pdb"
    y = (
        np.array(
            [
                [float(row[i : i + 8]) for i in (30, 38, 46)]
                for row in ref.read_text().splitlines()
                if row.startswith("ATOM") and row[12:16].strip() == "CA"
            ]
        )
        / 10
    )
    end = distances(c, y)[0]
    return c, phase, d0, d0 + (end - d0) * np.array([0.85, 0.95, 1.0, 1.05])[:, None]


def paths(a):
    mode = os.environ["V10_MODE"]
    c, phase, d0, ends = profile(a, mode)
    net = network(a)
    proposals = []
    for skew in (0.0, 0.45, -0.45):
        for end in ends:
            x = a.copy()
            images = [x]
            for t in np.arange(1, 17) / 16:
                f = t + skew * phase * t * (1 - t)
                target = d0 + (end - d0) * f
                x = move(x, net, target, c)
                images.append(x)
            proposals.append(np.stack(images))
    return np.stack(proposals)


def score(p):
    d = np.linalg.norm(p[-1, LID][:, None] - p[-1, NMP][None, :], axis=2)
    return compact(p) + 0.004 * np.sum(d < 0.82) - 10.0 * np.sum(np.maximum(0.45 - d, 0.0) ** 2)


INDEX = np.arange(1, 215)
NMP = (INDEX >= 30) & (INDEX <= 59)
LID = (INDEX >= 122) & (INDEX <= 159)
CORE = ~(LID | NMP)
LOOP = (INDEX >= 10) & (INDEX <= 17)
STEPS = 16
GROUPS = ("together", "lid_first", "nmp_first")


def unit(v):
    return v / np.linalg.norm(v, axis=-1, keepdims=True)


def collective(x):
    """Two distances to the open structure's P-loop, and their Jacobian."""
    c = np.stack([(g / g.sum()) - (LOOP / LOOP.sum()) for g in (LID, NMP)])
    v = c @ x
    return np.linalg.norm(v, axis=1), (c[..., None] * unit(v)[:, None, :]).reshape(2, -1)


def network(a):
    i, j = np.triu_indices(len(a), 1)
    d = np.linalg.norm(a[i] - a[j], axis=1)
    edges = d <= 1.03
    k = np.where(j - i == 1, 90.0, np.where(j - i <= 3, 8.0, np.where(d < 0.76, 2.0, 0.45)))
    return i, j, d, edges, k


def move(x, net, target, c):
    # A regularized Gauss-Newton step with regularized distance constraints.
    i, j, d, bond, k = net
    v = x[i] - x[j]
    r = np.linalg.norm(v, axis=1)
    clash = (j - i >= 4) & (r < np.minimum(d, 0.44))
    active = bond | clash
    strength = (k * bond + 35 * clash)[active]
    residual = (k * bond * (r - d) + 35 * clash * (r - np.minimum(d, 0.44)))[active]
    a, b = i[active], j[active]
    u = unit(v[active])
    g = np.zeros_like(x)
    np.add.at(g, a, residual[:, None] * u)
    np.add.at(g, b, -residual[:, None] * u)
    h = np.zeros((214, 3, 214, 3))
    blocks = strength[:, None, None] * u[:, :, None] * u[:, None, :]
    h[a, :, b, :] = -blocks
    h[b, :, a, :] = -blocks
    diag = -h.sum(2) + 0.045 * np.eye(3)
    q = np.arange(214)
    h[q, :, q, :] = diag
    values, jac = distances(c, x)
    solved = np.linalg.solve(h.reshape(642, 642), np.column_stack([-g.ravel(), jac.T]))
    free, response = solved[:, 0], solved[:, 1:]
    mult = np.linalg.solve(
        jac @ response + 0.01 * np.eye(len(target)), target - values - jac @ free
    )
    update = (free + response @ mult).reshape(214, 3)
    cap = np.linalg.norm(update, axis=1).max()
    return x + update * min(1.0, 0.18 / max(1e-10, cap))


def compact(p):
    # Reward compaction while penalizing nonnative overlaps and bond distortion.
    i, j = np.triu_indices(214, 4)
    d = np.linalg.norm(p[:, i] - p[:, j], axis=2)
    penalty = np.square(np.maximum(0, np.minimum(d[0], 0.40) - d)).sum(1).max()
    strain = np.abs(
        np.linalg.norm(np.diff(p, axis=1), axis=2) - np.linalg.norm(np.diff(p[0], axis=0), axis=1)
    ).max()
    progress = 1 - collective(p[-1])[0] / collective(p[0])[0]
    return float(progress.sum() - 20 * penalty - 12 * strain)


def lottery(values):
    rng = np.random.default_rng(SEED)
    winners, probs = [], []
    for group, row in enumerate(np.asarray(values).reshape(3, 4)):
        q = np.exp((row - row.max()) / 0.10)
        p = 0.5 / 4 + 0.5 * q / q.sum()
        probs.extend(p)
        winners.append(4 * group + rng.choice(4, p=p))
    return np.array(winners), np.array(probs)


def lift(ca, frame, x, owner):
    """Transport each residue by the Kabsch frame of its local open neighbours."""
    d = np.linalg.norm(ca[:, None] - ca[None, :], axis=-1)
    w = np.exp(-((d / 0.68) ** 2))
    a = ca[None, :, :] - ca[:, None, :]
    b = frame[None, :, :] - frame[:, None, :]
    u, _, vt = np.linalg.svd((a * w[:, :, None]).transpose(0, 2, 1) @ b)
    u[:, :, -1] *= np.linalg.det(u @ vt)[:, None]
    rot = u @ vt
    return frame[owner] + np.einsum("ni,nij->nj", x - ca[owner], rot[owner])
