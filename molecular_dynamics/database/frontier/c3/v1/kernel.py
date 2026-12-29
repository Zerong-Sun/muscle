"""Cause-specific, continuous-time event kernels. No oracle or scoring imports."""

from dataclasses import dataclass

import numpy as np
from protocol import CURVE, CUT, MODELS, UNIT, contexts


@dataclass(frozen=True)
class Episodes:
    """One row per entrance context, one column per independent observation."""

    duration: np.ndarray
    dest: np.ndarray  # -1 means administratively censored
    known: np.ndarray
    unit: str = UNIT
    continuous: bool = True
    valid_time: bool = True

    def validate(self, ctx):
        t, j, known = self.duration, self.dest, self.known
        if self.unit != UNIT or self.continuous is not True or self.valid_time is not True:
            raise ValueError("ineligible clock or units")
        if (
            t.ndim != 2
            or len(t) != len(ctx)
            or t.shape != j.shape
            or t.shape != known.shape
            or known.dtype != bool
            or not np.issubdtype(j.dtype, np.integer)
        ):
            raise ValueError("invalid event array")
        if not np.all(np.isfinite(t) & (t > 0)) or j.min() < -1 or j.max() > max(x[0] for x in ctx):
            raise ValueError("invalid time or exit")
        if np.any(j == np.array(ctx)[:, :1]):
            raise ValueError("self exit")


def fit(data, n, model):
    """MLE from event counts / time at risk, with administrative right censoring."""
    ctx = contexts(n)
    data.validate(ctx)
    if model not in MODELS:
        raise ValueError("unknown model")
    t, j, known = data.duration, data.dest, data.known
    groups = np.arange(len(ctx)) if model == "history" else np.array(ctx)[:, 0]
    risk = np.column_stack(
        [(known * x).sum(1) for x in (np.minimum(t, CUT), np.maximum(t - CUT, 0))]
    )
    counts = np.stack(
        [
            np.column_stack([(known & part & (j == k)).sum(1) for k in range(n)])
            for part in (t < CUT, t >= CUT)
        ],
        axis=1,
    )
    if model == "ctmc":
        risk[:] = risk.sum(1, keepdims=True)
        counts[:] = counts.sum(1, keepdims=True)
    pooled = np.eye(groups.max() + 1)[groups].T
    exposure = pooled @ risk
    events = np.einsum("gc,cbj->gbj", pooled, counts)
    if np.any(exposure <= 0) or np.any(events.sum(-1) < 20):
        raise ValueError("insufficient events in an entrance or time bin")
    return (events / exposure[..., None])[groups]


def survival(rates, times, age=0.0):
    """Residual survival S(a+t)/S(a) for each entrance."""
    t = np.asarray(times)
    if not np.isfinite(age) or age < 0 or not np.isfinite(t).all() or (t < 0).any():
        raise ValueError("invalid age or horizon")
    first = np.minimum(t, max(CUT - age, 0))
    return np.exp(-rates.sum(2) @ np.stack((first, t - first)))


def analytic(rates):
    """Integrate the first two moments and joint exit measure, then solve MFPT."""
    n = rates.shape[2]
    ctx = np.array(contexts(n))
    a, b = rates.sum(2).T
    s = np.exp(-a * CUT)
    mass = np.stack((1 - s, s), axis=1)
    channel = rates / rates.sum(2, keepdims=True)
    joint = channel * mass[..., None]
    exits = joint.sum(1)
    mean = (1 - s) / a + s / b
    first = (1 - s) / a - s * CUT  # E[T indicator(T < CUT)]
    second = 2 * (first / a + s * (CUT + 1 / b) / b)
    fwd = (ctx[:, 0] + 1) % n
    k = np.arange(len(ctx))
    prob = exits[k, fwd]
    cov = channel[k, 0, fwd] * first + channel[k, 1, fwd] * (mean - first) - mean * prob
    sd = np.sqrt(np.maximum(0, (second - mean**2) * prob * (1 - prob)))
    corr = np.divide(cov, sd, out=np.full(len(ctx), np.nan), where=sd > 1e-7)
    # Direction and water on re-entry are fresh fair bits by experimental design.
    transition = exits[:, ctx[:, 0]] * (ctx[:, 0, None] == ctx[:, 1]) / 4
    transient = ctx[:, 0] != n - 1
    block = transition[np.ix_(transient, transient)]
    hit = np.zeros(len(ctx))
    hit[transient] = np.linalg.solve(np.eye(len(block)) - block, mean[transient])
    return dict(
        exit=exits,
        survival=survival(rates, CURVE),
        early=joint[:, 0],
        mean=mean,
        corr=corr,
        hit=hit,
    )


def validate_starts(rates, ids, ages):
    if (
        ids.ndim != 1
        or ids.shape != ages.shape
        or not np.issubdtype(ids.dtype, np.integer)
        or np.any((ids < 0) | (ids >= len(rates)))
        or not np.isfinite(ages).all()
        or np.any(ages < 0)
    ):
        raise ValueError("invalid entry index or age")


def draw(rng, rates, ids, ages):
    """Race competing exponential clocks. Restart them only at the rate change."""
    validate_starts(rates, ids, ages)
    left = np.maximum(CUT - ages, 0)
    early, late = rates[ids].transpose(1, 0, 2)
    with np.errstate(divide="ignore"):
        timers = rng.standard_exponential(early.shape) / early
        late_ids = timers.min(1) >= left
        tail = late[late_ids]
        timers[late_ids] = left[late_ids, None] + rng.standard_exponential(tail.shape) / tail
    return timers.min(1), timers.argmin(1)


def advance(rng, rates, ids, ages, horizon, lags=()):
    """Evolve to a fixed horizon. Preserve entry marks and elapsed age across calls."""
    n = rates.shape[-1]
    ctx = np.array(contexts(n))
    if (
        not np.isfinite(horizon)
        or horizon < 0
        or any(not np.isfinite(lag) or not 0 <= lag <= horizon for lag in lags)
    ):
        raise ValueError("lag outside simulated horizon")
    validate_starts(rates, ids, ages)
    ids = ids.copy()
    ages = ages.astype(float, copy=True)
    now = np.zeros(len(ids))
    snapshots = np.empty((len(ids), len(lags)), dtype=np.int8)
    lookup = np.full((n, n, 4), -1, dtype=int)
    for index, (i, p, d, w) in enumerate(ctx):
        lookup[i, p, d + 1 + w] = index
    active = np.arange(len(ids))
    for _ in range(1000):
        if not len(active):
            return ids, ages, snapshots
        old = ids[active]
        wait, dest = draw(rng, rates, old, ages[active])
        end = now[active] + wait
        state = ctx[old, 0]
        for col, lag in enumerate(lags):
            mask = (now[active] <= lag) & (lag < end)
            snapshots[active[mask], col] = state[mask]
        jump = end <= horizon
        done = active[~jump]
        ages[done] += horizon - now[done]
        active = active[jump]
        now[active] = end[jump]
        ids[active] = lookup[dest[jump], state[jump], rng.integers(4, size=len(active))]
        ages[active] = 0.0
    raise RuntimeError("propagation cap reached")


def occupancy(samples, c, n):
    """Per-entrance occupation probabilities at each saved lag."""
    return np.stack(
        [(samples == i).reshape(c, -1, samples.shape[-1]).mean(1) for i in range(n)], axis=-1
    )
