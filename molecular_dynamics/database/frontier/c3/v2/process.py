"""Two competing-risk segments per entry, with no access to the generating law."""

import numpy as np


def _parameters(rates, cuts):
    rates = np.asarray(rates, dtype=float)
    cuts = np.asarray(cuts, dtype=float)
    if (
        rates.ndim != 3
        or rates.shape[1] != 2
        or rates.shape[2] < 2
        or cuts.shape != (len(rates),)
        or not np.isfinite(cuts).all()
        or np.any(cuts < 0)
        or np.any(rates < 0)
    ):
        raise ValueError("invalid rates or cuts")
    totals = rates.sum(2)
    if not np.isfinite(totals).all() or np.any(totals <= 0):
        raise ValueError("each segment needs a finite positive exit rate")
    return rates, cuts


def _entries(rates, ctx):
    n = rates.shape[2]
    arr = np.asarray(ctx)
    if arr.shape != (len(rates), 4) or not np.issubdtype(arr.dtype, np.integer):
        raise ValueError("invalid entry array")
    lookup = np.full((n, n, 4), -1, dtype=int)
    for k, (state, previous, direction, water) in enumerate(arr):
        if not (
            0 <= state < n
            and 0 <= previous < n
            and state != previous
            and direction in (-1, 1)
            and water in (0, 1)
        ):
            raise ValueError("invalid entry")
        lookup[state, previous, direction + 1 + water] = k
    if len(arr) != n * (n - 1) * 4 or (lookup[~np.eye(n, dtype=bool)] < 0).any():
        raise ValueError("missing or duplicated entry")
    state = arr[:, 0]
    if (rates[np.arange(len(arr)), :, state] != 0).any():
        raise ValueError("self exit")
    return state, arr[:, 1], lookup


def _starts(rates, ids, ages):
    ids, ages = np.asarray(ids), np.asarray(ages, dtype=float)
    if (
        ids.ndim != 1
        or ids.shape != ages.shape
        or not np.issubdtype(ids.dtype, np.integer)
        or np.any((ids < 0) | (ids >= len(rates)))
        or not np.isfinite(ages).all()
        or np.any(ages < 0)
    ):
        raise ValueError("invalid entry index or age")
    return ids, ages


def analytic(rates, cuts, ctx, curve, early):
    """Integrate the joint law at fixed observation times and solve the renewal equation."""
    rates, cuts = _parameters(rates, cuts)
    state, previous, _ = _entries(rates, ctx)
    n = rates.shape[-1]
    t = np.append(np.asarray(curve), early)
    if not np.isfinite(t).all() or np.any(t < 0):
        raise ValueError("invalid observation time")
    a, b = rates.sum(2).T
    p, q = (rates / rates.sum(2, keepdims=True)).transpose(1, 0, 2)
    h = a * cuts
    before, after = -np.expm1(-h), np.exp(-h)
    exits = before[:, None] * p + after[:, None] * q

    # Evaluate both cause-specific cumulative incidences even between grid points.
    x = a[:, None] * np.minimum(t, cuts[:, None])
    y = b[:, None] * np.maximum(t - cuts[:, None], 0)
    cif = (-np.expm1(-x))[:, :, None] * p[:, None, :]
    cif += (after[:, None] * -np.expm1(-y))[:, :, None] * q[:, None, :]

    mean = before / a + after / b
    # E[T 1(T < cut)] = (1 - (1+h) exp(-h)) / a.
    truncated = -np.expm1(np.log1p(h) - h) / a
    second = 2 * (truncated / a + after * (cuts + 1 / b) / b)
    fwd = (np.arange(len(state)), (state + 1) % n)
    prob = exits[fwd]
    cov = (p[fwd] - q[fwd]) * (truncated - before * mean)
    sd = np.sqrt(np.maximum(0, (second - mean**2) * prob * (1 - prob)))
    corr = np.divide(cov, sd, out=np.full(len(state), np.nan), where=sd > 1e-7)

    # On arrival, retain the origin and draw two fresh, independent fair marks.
    transition = exits[:, state] * (state[:, None] == previous[None, :]) / 4
    transient = state != n - 1
    block = transition[np.ix_(transient, transient)]
    hit = np.zeros(len(state))
    hit[transient] = np.linalg.solve(np.eye(len(block)) - block, mean[transient])

    level = -np.log1p(-np.array([0.025, 0.975]))
    interval = np.minimum(level / a[:, None], cuts[:, None])
    interval += np.maximum(level - h[:, None], 0) / b[:, None]
    return dict(
        exit=exits,
        survival=np.exp(-x[:, :-1] - y[:, :-1]),
        early=cif[:, -1],
        mean=mean,
        corr=corr,
        hit=hit,
        interval=interval,
        cif=cif[:, :-1],
    )


def _race(rng, rates, cuts, ids, ages):
    left = np.maximum(cuts[ids] - ages, 0)
    early, late = rates[ids].transpose(1, 0, 2)
    # Zero rates never win. Rerace survivors just at their own change point.
    with np.errstate(divide="ignore"):
        timers = rng.standard_exponential(early.shape) / early
        crossed = timers.min(1) >= left
        tail = late[crossed]
        timers[crossed] = left[crossed, None] + rng.standard_exponential(tail.shape) / tail
    dest = timers.argmin(1)
    return timers[np.arange(len(ids)), dest], dest


def draw(rng, rates, cuts, ids, ages):
    """Sample a residual wait and next state conditional on survival to each age."""
    rates, cuts = _parameters(rates, cuts)
    ids, ages = _starts(rates, ids, ages)
    return _race(rng, rates, cuts, ids, ages)


def advance(rng, rates, cuts, ctx, ids, ages, horizon, lags=()):
    """Return the terminal entry, age and observed states at the requested lags."""
    rates, cuts = _parameters(rates, cuts)
    states, _, lookup = _entries(rates, ctx)
    ids, ages = _starts(rates, ids, ages)
    if (
        not np.isfinite(horizon)
        or horizon < 0
        or any(not np.isfinite(t) or not 0 <= t <= horizon for t in lags)
    ):
        raise ValueError("lag outside simulated horizon")
    ids, ages = ids.copy(), ages.copy()
    now = np.zeros(len(ids))
    snapshots = np.empty((len(ids), len(lags)), dtype=np.int8)
    active = np.arange(len(ids))
    for _ in range(1000):
        if not len(active):
            return ids, ages, snapshots
        old = ids[active]
        wait, dest = _race(rng, rates, cuts, old, ages[active])
        start = now[active]
        end = start + wait
        state = states[old]
        for col, lag in enumerate(lags):
            mask = (start <= lag) & (lag < end)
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
