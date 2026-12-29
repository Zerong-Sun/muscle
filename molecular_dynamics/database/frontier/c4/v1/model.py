"""Synthetic C4 processes. The fitter receives labels and sampled fragments only."""

import json
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from .grid import generator

HERE = Path(__file__).resolve().parent
CFG = json.loads((HERE / "protocol.json").read_text())


@dataclass(frozen=True)
class Labels:
    index: np.ndarray
    direction: np.ndarray
    dt: float

    @property
    def a(self):
        return self.index <= CFG["a_last"]

    @property
    def b(self):
        return self.index >= CFG["b_first"]

    @property
    def withheld(self):
        return np.isin(self.index, CFG["withheld_origins"])

    @property
    def starts(self):
        return np.flatnonzero(~self.b)

    @property
    def methods(self):
        common = ("bins", "galerkin", "conditional")
        return common + (("history",) if self.direction.any() else ())


def process(name):
    n = CFG["intervals"]
    if name != "persistent":
        _, _, L, mu = generator(name, n)
        dt = 0.9 / (-np.diag(L)).max()
        p = np.eye(n + 1) + dt * L
        return Labels(np.arange(n + 1), np.zeros(n + 1, int), dt), p, mu
    # State is (position, signed last displacement). Omit impossible wall histories.
    states = [(i, d) for i in range(n + 1) for d in (-1, 1) if 0 <= i - d <= n]
    labels = Labels(*np.asarray(states).T, 1.0)
    p = np.zeros((len(states), len(states)))
    for s, (i, d) in enumerate(states):
        keep = CFG["persistence"]
        for step, weight in ((d, keep), (-d, 1 - keep)):
            if not 0 <= i + step <= n:
                step = -step
            p[s, states.index((i + step, step))] += weight
    return labels, p, labels.a / labels.a.sum()


def stream(name, stage, repeat=0):
    return np.random.default_rng([CFG["seed"], CFG["systems"].index(name), stage, repeat])


def fragments(p, starts, n, lag, rng):
    """Independent launches with the original integer time grid, including time zero."""
    paths = np.empty((len(starts) * n, lag + 1), dtype=int)
    paths[:, 0] = np.repeat(starts, n)
    for state in range(len(p)):
        if (p[state] < 0).any() or abs(p[state].sum() - 1) > 1e-12:
            raise ValueError("invalid transition probabilities")
    # Each benchmark row has at most three destinations.
    dest = np.argsort(-p, axis=1)[:, :3]
    cdf = np.cumsum(np.take_along_axis(p, dest, axis=1), axis=1)
    if (cdf[:, -1] < 1 - 1e-12).any():
        raise ValueError("too many destinations")
    for t in range(lag):
        s = paths[:, t]
        u = rng.random(len(s))
        k = (u >= cdf[s, 0]).astype(int) + (u >= cdf[s, 1])
        paths[:, t + 1] = dest[s, k]
    return paths


def stopped(paths, boundary):
    """A miss is censored at the lag. Its endpoint value still enters the equation."""
    hit = boundary[paths]
    steps = np.where(hit.any(axis=1), hit.argmax(axis=1), paths.shape[1] - 1)
    return paths[np.arange(len(paths)), steps], steps


def moments(labels, paths):
    """Sufficient statistics for the two stopped equations, by starting state."""
    s = paths[:, 0]
    size = len(labels.index)
    eq, _ = stopped(paths, labels.a | labels.b)
    em, elapsed = stopped(paths, labels.b)

    def counts(end):
        return np.bincount(size * s + end, minlength=size**2).reshape(size, size)

    return counts(eq), counts(em), labels.dt * np.bincount(s, weights=elapsed, minlength=size)
