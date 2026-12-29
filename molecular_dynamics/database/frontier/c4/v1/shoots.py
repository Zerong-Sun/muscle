"""Independent finite-chain launches for validating q and mean first-passage times."""

import numpy as np


def _reachable(edges, seeds):
    seen = np.zeros(len(edges), dtype=bool)
    todo = list(seeds)
    while todo:
        i = todo.pop()
        if not seen[i]:
            seen[i] = True
            todo.extend(np.flatnonzero(edges[i] & ~seen))
    return seen


def launch(p, a, b, starts, n, rng, limit=200000):
    """Return (B-before-A indicator, first step in B) per start and replicate.

    A visit at time zero counts. Only B stops the walk. Reject the entire
    batch if B need not be reached or if any draw exceeds the step budget.
    No fitted operators or reference solutions enter this sampler.
    """
    p = np.array(p, dtype=float, copy=True)
    a, b, starts = map(np.asarray, (a, b, starts))
    if (
        p.ndim != 2
        or p.shape[0] != p.shape[1]
        or not np.isfinite(p).all()
        or (p < 0).any()
        or not np.allclose(p.sum(1), 1, rtol=0, atol=1e-12)
    ):
        raise ValueError("p must be a finite row-stochastic matrix")
    if any(m.dtype != bool or m.shape != (len(p),) or not m.any() for m in (a, b)) or (a & b).any():
        raise ValueError("A and B must be disjoint nonempty boolean masks")
    if (
        starts.ndim != 1
        or starts.dtype.kind not in "iu"
        or (starts < 0).any()
        or (starts >= len(p)).any()
    ):
        raise ValueError("starts must be a vector of valid state indices")
    if (
        not isinstance(n, (int, np.integer))
        or n < 1
        or not isinstance(limit, (int, np.integer))
        or limit < 0
    ):
        raise ValueError("n must be positive and limit nonnegative integers")

    # Check only classes accessible *before* hitting B. A rare path into a
    # trap invalidates an unconditional mean even if all sampled paths escape.
    p[b] = 0
    np.fill_diagonal(p, 0)
    edges = p > 0
    accessible = _reachable(edges, np.unique(starts))
    if (accessible & ~_reachable(edges.T, np.flatnonzero(b))).any():
        raise RuntimeError("B is not reached almost surely from every start")

    # Pack off-diagonal destinations. The holding time and conditional exit
    # are independent, so skipping self-loops preserves the integer clock.
    rates = p.sum(1)
    width = int(edges.sum(1).max(initial=1))
    dest = np.zeros((len(p), width), dtype=np.intp)
    cdf = np.ones((len(p), width - 1))
    for i in np.flatnonzero(rates):
        neighbors = np.flatnonzero(edges[i])
        dest[i, : len(neighbors)] = neighbors
        cdf[i, : len(neighbors) - 1] = np.cumsum(p[i, neighbors[:-1]]) / rates[i]
    rates = np.minimum(rates, 1)

    state = np.repeat(starts, n)
    hit = (~a[state]).astype(np.int8)
    steps = np.zeros(len(state), dtype=np.int64)
    active = np.flatnonzero(~b[state])
    state = state[active]
    while active.size:
        wait = rng.geometric(rates[state])
        if ((wait <= 0) | (wait > limit - steps[active])).any():
            raise RuntimeError(f"first passage exceeds step limit {limit}")
        steps[active] += wait
        if width == 1:
            state = dest[state, 0]
        else:
            u = rng.random(len(state))
            slot = (u >= cdf[state, 0]).astype(np.intp)
            for k in range(1, width - 1):
                slot += u >= cdf[state, k]
            state = dest[state, slot]
        hit[active[a[state]]] = 0
        keep = ~b[state]
        active, state = active[keep], state[keep]
    return hit.reshape(len(starts), n), steps.reshape(len(starts), n)
