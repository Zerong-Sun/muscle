"""Synthetic launch laws and an independent first-passage oracle for C3."""

import numpy as np

CUT = 2.0


def rates(case, contexts):
    """Cause-specific rates before and after age 2, indexed by entry and exit."""
    if case not in ("double", "triple", "memory"):
        raise ValueError(f"Unknown case {case}")
    n = 2 if case == "double" else 3
    table = np.zeros((len(contexts), 2, n))
    for k, (state, previous, direction, water) in enumerate(contexts):
        if case == "double":
            table[k, :, 1 - state] = (1 / 9, 1.0)[state]
            continue
        # A cyclic coordinate distinguishes the two possible exits at each well.
        plus, minus = (state + 1) % n, (state - 1) % n
        if case == "triple":
            total = np.array([(0.20, 0.65, 0.24)[state], (0.68, 0.18, 0.56)[state]])
            p_plus = np.array([0.86, 0.14])
        else:
            side = 1 if previous == plus else -1
            d, w = direction, 2 * water - 1
            total = np.array(
                [
                    0.53 + 0.09 * d + 0.13 * w + 0.02 * side,
                    0.36 - 0.085 * d - 0.11 * w - 0.025 * side,
                ]
            )
            p_plus = np.array(
                [
                    0.50 + 0.24 * side + 0.11 * d + 0.08 * w,
                    0.50 - 0.18 * side + 0.13 * d + 0.10 * w,
                ]
            )
        table[k, :, plus] = total * p_plus
        table[k, :, minus] = total * (1 - p_plus)
    return table


def draw(rng, hazard):
    """Sample one event per row by inversion of the integrated hazard."""
    early, late = hazard.sum(axis=2).T
    budget = rng.standard_exponential(len(hazard))
    excess = budget - CUT * early
    wait = np.where(excess < 0, budget / early, CUT + excess / late)
    causes = hazard[np.arange(len(hazard)), (excess >= 0).astype(int)]
    cumulative = causes.cumsum(axis=1)
    u = rng.random(len(hazard)) * cumulative[:, -1]
    destination = (cumulative <= u[:, None]).sum(axis=1)
    return wait, destination


def _lookup(contexts, n):
    """Index fresh entries by (destination, origin, independent fair bit pair)."""
    index = np.full((n, n, 4), -1, dtype=int)
    for k, (state, previous, direction, water) in enumerate(contexts):
        index[state, previous, direction + 1 + water] = k
    if (index[~np.eye(n, dtype=bool)] < 0).any():
        raise ValueError("Missing entry context")
    return index


def rollout(rng, hazard, contexts, starts, lags, target):
    """Independent launches from age zero. Continue until both hit and last lag."""
    lookup = _lookup(contexts, hazard.shape[-1])
    state = np.asarray(contexts)[:, 0]
    count = len(starts)
    lags = np.asarray(lags)
    snapshots = np.empty((count, len(lags)), dtype=int)
    hit = np.where(state[starts] == target, 0.0, np.inf)
    active, entry = np.arange(count), np.asarray(starts)
    now = np.zeros(count)
    first_wait, first_destination = draw(rng, hazard[entry])
    wait, destination = first_wait, first_destination
    while active.size:
        end = now + wait
        current = state[entry]
        for col, lag in enumerate(lags):
            spans = (now <= lag) & (lag < end)
            snapshots[active[spans], col] = current[spans]
        first = (destination == target) & np.isinf(hit[active])
        hit[active[first]] = end[first]
        keep = (end <= lags[-1]) | np.isinf(hit[active])
        active, now = active[keep], end[keep]
        entry = lookup[destination[keep], current[keep], rng.integers(4, size=active.size)]
        wait, destination = draw(rng, hazard[entry])
    return first_wait, first_destination, snapshots, hit


def exact(hazard, contexts, target):
    """Integrate survival and solve the embedded renewal equations by entry."""
    early, late = hazard.sum(axis=2).T
    exposure = np.column_stack((-np.expm1(-CUT * early) / early, np.exp(-CUT * early) / late))
    mean_wait = exposure.sum(axis=1)
    exits = np.einsum("kt,ktj->kj", exposure, hazard)
    state, previous = np.asarray(contexts)[:, :2].T
    # Each compatible next (direction, water) pair has conditional mass 1/4.
    transition = exits[:, state] * (state[:, None] == previous[None, :]) / 4
    transient = state != target
    q = transition[np.ix_(transient, transient)]
    mfpt = np.zeros(len(contexts))
    mfpt[transient] = np.linalg.solve(np.eye(len(q)) - q, mean_wait[transient])
    return mean_wait, mfpt
