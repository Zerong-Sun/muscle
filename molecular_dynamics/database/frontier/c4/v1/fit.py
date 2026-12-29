"""Fit stopped equations without looking up a generator, reference solution or test data."""

import numpy as np

from .model import CFG, moments


class MissingSupport(ValueError):
    pass


def check_support(labels, paths):
    """Use observed directed edges before B, never the interpolated transition matrix."""
    n = len(labels.index)
    keep = ~np.logical_or.accumulate(labels.b[paths[:, :-1]], axis=1)
    edges = paths[:, :-1][keep] * n + paths[:, 1:][keep]
    counts = np.bincount(edges, minlength=n * n).reshape(n, n)
    for target, stop, label in (
        (labels.b, labels.b, "B"),
        (labels.a, labels.a | labels.b, "A before B"),
        (labels.b, labels.a | labels.b, "B before A"),
    ):
        seen = target.copy()
        while True:
            old = seen.copy()
            seen |= ~stop & (counts[:, seen] > 0).any(axis=1)
            if np.array_equal(old, seen):
                break
        if not seen[~stop].all():
            missing = np.unique(labels.index[~stop & ~seen])
            raise MissingSupport(f"no observed route to {label} from positions {missing.tolist()}")
    return counts


def basis(labels, task, method):
    """Use disjoint indicators or linear hats, zero on the relevant boundary."""
    pos = labels.index
    active = ~labels.b
    if task == "q":
        active &= ~labels.a
    if method == "bins":
        bins = (pos - (7 if task == "q" else 0)) // 3
        return ((bins[:, None] == np.unique(bins[active])) & active[:, None]).astype(float)
    # Include the first interior nodes to represent directional boundary layers.
    knots = (
        [6, 7, 8, 10, 12, 14, 16, 17, 18]
        if task == "q"
        else [0, 1, 2, 4, 6, 8, 10, 12, 14, 16, 17, 18]
    )
    phi = np.column_stack([np.interp(pos, knots, v) for v in np.eye(len(knots))])
    phi = phi[:, int(task == "q") : -1] * active[:, None]
    if method == "history":
        phi = np.column_stack([phi * (labels.direction == d)[:, None] for d in (-1, 1)])
        phi = phi[:, phi.any(axis=0)]
    return phi


def projected(labels, stats, method):
    """Solve Phi' (D - C) (g + Phi w) = Phi' t with observed stopped counts C."""
    result = {}
    for task, c in zip(("q", "m"), stats[:2], strict=True):
        phi = basis(labels, task, method)
        g = labels.b.astype(float) if task == "q" else np.zeros(len(c))
        t = np.zeros(len(c)) if task == "q" else stats[2]
        d = np.diag(c.sum(axis=1)) - c
        op = phi.T @ d @ phi
        rhs = phi.T @ (t - d @ g)
        coef = np.linalg.solve(op, rhs)
        result.update(
            {
                task: g + phi @ coef,
                f"{task}_op": op,
                f"{task}_rhs": rhs,
                f"{task}_coef": coef,
                f"{task}_basis": phi,
            }
        )
    return result


def conditional(labels, paths):
    """Estimate the conditional displacement law. Only the initial step is used."""
    k = CFG["b_first"]
    x, y = labels.index[paths[:, :2]].T
    if (np.abs(y - x) > 1).any() or (x >= k).any():
        raise ValueError("conditional model needs local jumps from non-B starts")
    counts = np.bincount(x * 3 + y - x + 1, minlength=k * 3).reshape(k, 3)
    seen = counts.sum(axis=1) > 0
    if not (seen[0] and seen[-1]) or not np.array_equal(
        np.flatnonzero(~seen), CFG["withheld_origins"]
    ):
        raise MissingSupport("unexpected missing origins")
    probs = counts[seen] / counts[seen].sum(axis=1, keepdims=True)
    rows = np.arange(k)
    p = np.zeros((k + 1, k + 1))
    for step, weights in zip((-1, 0, 1), probs.T, strict=True):
        r = rows[rows + step >= 0]
        p[r, r + step] = np.interp(r, rows[seen], weights)
    p[k, k] = 1
    result = {"transition": p}
    for task, first in (("q", CFG["a_last"] + 1), ("m", 0)):
        inside = slice(first, k)
        op = np.eye(k - first) - p[inside, inside]
        rhs = p[inside, k] if task == "q" else np.full(k, labels.dt)
        coef = np.linalg.solve(op, rhs)
        phi = np.eye(k + 1)[np.minimum(labels.index, k), inside]
        result.update(
            {
                task: phi @ coef + (labels.b if task == "q" else 0),
                f"{task}_op": op,
                f"{task}_rhs": rhs,
                f"{task}_coef": coef,
                f"{task}_basis": phi,
            }
        )
    return result


def valid(labels, q, m):
    return bool(
        np.isfinite(q).all()
        and np.isfinite(m).all()
        and (q >= 0).all()
        and (q <= 1).all()
        and (m[~labels.b] > 0).all()
        and (q[labels.a] == 0).all()
        and (q[labels.b] == 1).all()
        and (m[labels.b] == 0).all()
    )


def fit_batch(labels, paths):
    """Check raw coverage once, then compare models on the same launches."""
    if labels.withheld[paths[:, 0]].any():
        raise ValueError("withheld origin in training")
    counts = check_support(labels, paths)
    stats = moments(labels, paths)
    models = {}
    for method in labels.methods:
        if method == "conditional":
            models[method] = conditional(labels, paths)
        else:
            models[method] = projected(labels, stats, method)
    return counts, models
