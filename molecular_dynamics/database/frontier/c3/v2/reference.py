"""Independent synthetic observations for C3, with an age threshold per entrance."""

from pathlib import Path
from runpy import run_path

import numpy as np

# Reuse only v1's cause-specific rate table. No dependence on its time threshold
# or the candidate model. run_path leaves the caller's import path untouched.
hazard = run_path(str(Path(__file__).resolve().parents[1] / "v1/benchmark.py"))["rates"]


def draw(rng, rates, cuts, ids):
    """Invert integrated total hazard, then choose the cause at that exact age."""
    rates, cuts, ids = np.asarray(rates), np.asarray(cuts), np.asarray(ids)
    if rates.ndim != 3 or rates.shape[1] != 2 or cuts.shape != (len(rates),):
        raise ValueError("one pair of risk vectors and one threshold per entry required")
    if np.isnan(cuts).any() or (cuts < 0).any():
        raise ValueError("invalid threshold")
    totals = rates.sum(axis=2)
    if (rates < 0).any() or not np.isfinite(totals).all() or (totals <= 0).any():
        raise ValueError("invalid cause-specific risk")
    if (
        ids.ndim != 1
        or not np.issubdtype(ids.dtype, np.integer)
        or (ids < 0).any()
        or (ids >= len(rates)).any()
    ):
        raise ValueError("invalid entrance")

    early, late = totals[ids].T
    cut = cuts[ids]
    budget = rng.standard_exponential(len(ids))
    excess = budget - early * cut
    after = excess >= 0
    wait = budget / early
    wait[after] = cut[after] + excess[after] / late[after]
    cumulative = rates[ids, after.astype(int)].cumsum(axis=1)
    u = rng.random(len(ids)) * cumulative[:, -1]
    destination = (cumulative <= u[:, None]).sum(axis=1)
    return wait, destination


def training(rng, rates, cuts, known_count, unknown_count):
    """One row per entry. Retain only observed durations and administrative censoring."""
    c = len(rates)
    shape = (c, known_count + unknown_count)
    known = np.zeros(shape, dtype=bool)
    known[:, :known_count] = True
    t = np.empty(shape)
    j = np.empty(shape, dtype=np.int8)
    wait, dest = draw(rng, rates, cuts, np.repeat(np.arange(c), known_count))
    t[:, :known_count] = wait.reshape(c, known_count)
    j[:, :known_count] = dest.reshape(c, known_count)
    # Unknown initial fragments: condition on surviving a random inspection age
    # and retain only residual times. Match v1's order and rejection batches.
    for k in range(c):
        start = known_count
        while start < shape[1]:
            left, exit_state = draw(rng, rates, cuts, np.full(512, k))
            left -= rng.uniform(0, 4, len(left))
            take = np.flatnonzero(left > 0)[: shape[1] - start]
            end = start + len(take)
            t[k, start:end], j[k, start:end] = left[take], exit_state[take]
            start = end
    cutoff = rng.choice([1.0, 10.0], size=shape, p=[0.35, 0.65])
    j[t > cutoff] = -1
    return dict(duration=np.minimum(t, cutoff), dest=j, known=known)


def holdout(rng, rates, cuts, ctx, count, lags):
    """Run until both the final snapshot and the first hit on state n-1."""
    n = rates.shape[-1]
    lags = np.asarray(lags)
    if (
        lags.ndim != 1
        or lags.size == 0
        or not np.isfinite(lags).all()
        or np.any(lags < 0)
        or np.any(np.diff(lags) < 0)
    ):
        raise ValueError("invalid lag grid")
    lookup = np.full((n, n, 4), -1, dtype=int)
    for k, (state, prev, direction, water) in enumerate(ctx):
        lookup[state, prev, direction + 1 + water] = k
    if len(ctx) != len(rates) or (lookup[~np.eye(n, dtype=bool)] < 0).any():
        raise ValueError("incomplete entrance table")

    states = np.asarray(ctx)[:, 0]
    ids = np.repeat(np.arange(len(ctx)), count)
    rows = np.arange(len(ids))
    snapshots = np.empty((len(ids), len(lags)), dtype=np.int8)
    hit = np.where(states[ids] == n - 1, 0.0, np.inf)
    now = np.zeros(len(ids))
    first_wait, first_dest = draw(rng, rates, cuts, ids)
    wait, dest = first_wait, first_dest
    for _ in range(10000):
        end = now + wait
        current = states[ids]
        for col, lag in enumerate(lags):
            spans = (now <= lag) & (lag < end)
            snapshots[rows[spans], col] = current[spans]
        first = (dest == n - 1) & np.isinf(hit[rows])
        hit[rows[first]] = end[first]
        keep = (end <= lags[-1]) | np.isinf(hit[rows])
        rows, now = rows[keep], end[keep]
        if not rows.size:
            return dict(wait=first_wait, dest=first_dest.astype("i1"), snapshots=snapshots, hit=hit)
        # Previous state comes from this path. Draw two independent, fair
        # entrance marks as a single uniform bit pair on each re-entry.
        ids = lookup[dest[keep], current[keep], rng.integers(4, size=len(rows))]
        wait, dest = draw(rng, rates, cuts, ids)
    raise RuntimeError("hit or observation horizon unresolved at propagation cap")
