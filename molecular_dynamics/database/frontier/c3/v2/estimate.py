"""Training-only competing-risk change point estimation. No latent data imports."""

from dataclasses import dataclass

import numpy as np
from design import GRID, MIN_EVENTS, contexts


@dataclass
class Fit:
    cuts: np.ndarray
    rates: np.ndarray
    kind: str
    gains: tuple[float, float] = (0.0, 0.0)


def likelihood(counts, exposure):
    """Maximized log likelihood including exposure contributed by censored cases."""
    return (counts * (np.log(np.maximum(1, counts)) - np.log(exposure[..., None]) - 1)).sum(-1)


class RiskTable:
    """Sorted observed durations, exposure sums, and cause-specific exit counts."""

    def __init__(self, duration, dest, known, n, history):
        state = np.asarray(contexts(n))[:, 0]
        if (
            not (duration.shape == dest.shape == known.shape)
            or duration.ndim != 2
            or len(state) != len(duration)
            or known.dtype != bool
            or not np.issubdtype(dest.dtype, np.integer)
            or not np.all(np.isfinite(duration) & (duration > 0))
            or np.any((dest < -1) | (dest >= n) | (dest == state[:, None]))
        ):
            raise ValueError("invalid event record")
        self.group = np.arange(len(state)) if history else state
        self.states = state if history else np.arange(n)
        self.n = n
        self.records = []
        for k in range(len(self.states)):
            select = self.group == k
            keep = known[select]
            t = duration[select][keep]
            j = dest[select][keep]
            order = np.argsort(t)
            t, j = t[order], j[order]
            counts = np.vstack((np.zeros(n), np.cumsum(j[:, None] == np.arange(n), axis=0)))
            if counts[-1].sum() < MIN_EVENTS:
                raise ValueError("insufficient observed exits")
            self.records.append((t, np.r_[0.0, t.cumsum()], counts))

    def profile(self, k, grid):
        """Vectorized 2 log likelihood gains. Invalid splits cannot win."""
        t, total, counts = self.records[k]
        index = np.searchsorted(t, grid, side="left")
        left = total[index] + (len(t) - index) * grid
        right = total[-1] - left
        a, b = counts[index], counts[-1] - counts[index]
        valid = (a.sum(-1) >= MIN_EVENTS) & (b.sum(-1) >= MIN_EVENTS) & (left > 0) & (right > 0)
        gain = np.full(len(grid), -np.inf)
        gain[valid] = 2 * (
            likelihood(a[valid], left[valid])
            + likelihood(b[valid], right[valid])
            - likelihood(counts[-1], total[-1])
        )
        return gain

    def at(self, cuts, kind):
        """Refit at the supplied state cuts. Zero denotes a constant rate."""
        cuts = np.asarray(cuts)
        if cuts.shape != (self.n,) or np.any(~np.isfinite(cuts) | (cuts < 0)):
            raise ValueError("invalid state cuts")
        rates = np.empty((len(self.states), 2, self.n))
        for k, (t, total, counts) in enumerate(self.records):
            cut = cuts[self.states[k]]
            if cut == 0:
                rates[k] = counts[-1] / total[-1]
                continue
            idx = np.searchsorted(t, cut, side="left")
            left = total[idx] + (len(t) - idx) * cut
            events = np.stack([counts[idx], counts[-1] - counts[idx]])
            if min(events.sum(1)) < MIN_EVENTS or not 0 < left < total[-1]:
                raise ValueError("insufficient support for the specified cut")
            rates[k] = events / np.array([left, total[-1] - left])[:, None]
        return Fit(cuts[self.states[self.group]], rates[self.group], kind)

    def learn(self, grid=GRID):
        """Compare constant, common and state-specific cuts on penalized likelihood."""
        if not np.all(np.isfinite(grid) & (grid > 0)) or not np.all(np.diff(grid) > 0):
            raise ValueError("invalid search grid")
        gains = np.stack([self.profile(k, grid) for k in range(len(self.states))])
        counts = np.array([len(t) for t, _, _ in self.records])
        adjusted = gains - (self.n - 1) * np.log(counts[:, None])
        cost = 2 * np.log(len(grid))
        joint = adjusted.sum(0) - cost
        local = np.stack([adjusted[self.states == s].sum(0) for s in range(self.n)]) - cost
        values = local.max(1)
        shared, separate = joint.max(), np.maximum(0, values).sum()
        if max(shared, separate) <= 0:
            fit = self.at(np.zeros(self.n), "constant")
        elif shared >= separate:
            fit = self.at(np.full(self.n, grid[joint.argmax()]), "shared")
        else:
            fit = self.at(np.where(values > 0, grid[local.argmax(1)], 0.0), "by_state")
        fit.gains = (float(shared), float(separate))
        return fit
