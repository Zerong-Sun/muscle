"""Proposal pool and budget allocation. All descriptors are relative to A."""

import numpy as np
from model import align, norm, rms

ARMS = ("restart", "direct", "frontier", "hybrid", "reap_like")
SEEDS = tuple(range(31901, 31907))
ROUNDS = 4
GRID = (0.05, 0.1, 0.2, 0.5, 1.0, 2.0, 5.0)


def proposals(g, rng):
    """32 single-hinge rotations and 32 concerted low-mode displacements."""
    a = g.a
    i, j = g.core[:, g.native]
    cuts = np.arange(max(4, len(a) // 6), len(a) - max(4, len(a) // 6))
    weights = np.array([1 / (1 + np.sum((i <= k) & (j > k))) ** 2 for k in cuts])
    hinges = []
    for k in rng.choice(cuts, 16, p=weights / weights.sum()):
        axis = a[k + 1] - a[k]
        axis /= norm(axis)
        r = a[k + 1 :] - a[k]
        rad = r - np.outer(r @ axis, axis)
        theta = rng.uniform(0.15, 0.95)
        for t in (theta, -theta):
            x = a.copy()
            x[k + 1 :] += (np.cos(t) - 1) * rad + np.sin(t) * np.cross(axis, rad)
            hinges.append(x)
    w = rng.normal(size=(16, 6))
    w[:6] = np.eye(6)
    dx = (w @ g.modes.reshape(6, -1)).reshape(-1, *a.shape)
    dx *= (rng.uniform(0.10, 0.45, len(w)) / rms(a + dx, a))[:, None, None]
    modes = a + np.concatenate([dx, -dx])
    base = norm(np.diff(a, axis=0))
    for _ in range(24):
        diff = np.diff(modes, axis=1)
        correction = diff * (0.5 * (1 - base / norm(diff)))[:, :, None]
        modes[:, :-1] += correction
        modes[:, 1:] -= correction
    return align(np.concatenate([hinges, modes]), a)


def select(g, pool):
    """Six greedy medoids minimizing mean squared error and two farthest points."""
    feats = np.array([g.features(x) for x in pool])
    ok, retained, _, radius = feats.T
    good = np.flatnonzero((ok > 0) & (retained >= 0.70) & (radius <= 0.60))
    selected = []
    if good.size:
        flat = pool[good, 3:-3].reshape(len(good), -1)
        gram = flat @ flat.T
        d = np.diag(gram)[:, None] + np.diag(gram) - 2 * gram
        best = np.full(len(good), np.inf)
        for k in range(min(8, len(good))):
            score = -np.minimum(best, d).mean(axis=1) if k < 6 else best.copy()
            score[selected] = -np.inf
            p = int(score.argmax())
            selected.append(p)
            best = np.minimum(best, d[p])
    return good[selected].tolist() + [-1] * (8 - len(selected)), feats


def frontier(nodes, count):
    """Stratified outward branches plus one different signed projection."""
    choices = []
    for metric in ("contacts", "pose", "slow")[: count - 1]:
        if nodes:
            parent = max(nodes, key=lambda n: n[metric])
            choices.append((parent, metric))
            nodes = [n for n in nodes if n["id"] != parent["id"]]
    if nodes and choices:
        prior = np.stack([p["vector"] for p, _ in choices])
        other = max(nodes, key=lambda n: norm(n["vector"] - prior).min())
        choices.append((other, "diverse"))
    return choices


def reap_like(nodes, weights):
    """Small REAP-inspired comparator with a greedy bounded L1 weight update."""
    if not nodes:
        return []
    z = np.array([[n[k] for k in ("contacts", "pose", "slow")] for n in nodes])
    z = (z - z.mean(axis=0)) / np.maximum(z.std(axis=0), 1e-9)
    density = (norm(z[:, None] - z[None, :]) < 1).sum(axis=1)
    rare = density.argsort(kind="stable")[: max(4, len(z) // 2)]
    priority = abs(z[rare]).mean(axis=0).argsort()
    lo, hi = priority[0], priority[-1]
    step = min(0.10, weights[lo], 1 - weights[hi])
    weights[hi] += step
    weights[lo] -= step
    top = rare[np.argsort(-abs(z[rare]) @ weights, kind="stable")[:4]]
    return [(nodes[k], "rare") for k in top]
