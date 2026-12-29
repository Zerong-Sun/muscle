"""Predictive accuracy on independent, uncensored holdouts. Never refit in scoring."""

import numpy as np
from design import EARLY, LAGS, LIMITS, TEST, TIMES
from process import occupancy


def tv(x, y):
    return 0.5 * np.abs(x - y).sum(-1)


def markov_gap(lag):
    n = lag.shape[-1]
    p = lag.reshape(n, -1, len(LAGS), n).mean(1)
    twice = p[:, LAGS.index(2)] @ p[:, LAGS.index(2)]
    return tv(twice, p[:, LAGS.index(4)]).max()


def reference_stats(raw, ctx):
    c = len(ctx)
    n = max(row[0] for row in ctx) + 1
    t, j, hit = (raw[key].reshape(c, TEST) for key in ("wait", "dest", "hit"))
    fwd = j == (np.array(ctx)[:, :1] + 1) % n
    corr = np.full(c, np.nan)
    if n > 2:
        corr = ((t - t.mean(1, keepdims=True)) * fwd).mean(1) / (t.std(1) * fwd.std(1))
    return dict(
        exit=np.stack([(j == k).mean(1) for k in range(n)], 1),
        early=np.stack([((t < EARLY) & (j == k)).mean(1) for k in range(n)], 1),
        mean=t.mean(1),
        hit=hit.mean(1),
        corr=corr,
        survival=np.stack([(t > h).mean(1) for h in TIMES], 1),
        lag=occupancy(raw["snapshots"], c, n),
    )


def supremum(pred, t, j):
    """Max on the continuous time axis, checking both limits at each empirical jump."""
    rates = pred["rates"]
    cutoff = pred["cuts"][:, None]
    order = t.argsort(1)
    t, j = (np.take_along_axis(x, order, axis=1) for x in (t, j))
    if np.any(np.diff(t, axis=1) <= 0):
        raise ValueError("expected continuous independent first-event times")
    a, b = rates.sum(2).T[:, :, None]
    before = -np.expm1(-a * np.minimum(t, cutoff))
    after = -np.exp(-a * cutoff) * np.expm1(-b * np.maximum(0, t - cutoff))

    def gap(p, step, limit):
        right = np.cumsum(step, axis=1) / t.shape[1]
        return max(
            np.abs(right - p).max(),
            np.abs(right - step / t.shape[1] - p).max(),
            np.abs(right[:, -1] - limit).max(),
        )

    total = gap(before + after, np.ones_like(t), 1.0)
    joint = max(
        gap(
            before * rates[:, 0, k, None] / a + after * rates[:, 1, k, None] / b,
            j == k,
            pred["exit"][:, k],
        )
        for k in range(rates.shape[-1])
    )
    return total, joint


def evaluate(y, ref, raw):
    p, q = y["exit"], ref["exit"]
    c, n = p.shape
    t, j = (raw[key].reshape(c, TEST) for key in ("wait", "dest"))
    lo, hi = y["interval"].T[:, :, None]
    coverage = ((lo <= t) & (t <= hi)).mean(1)
    surv = np.abs(y["survival"] - ref["survival"])
    positive = ref["hit"] > 0
    sup, cif = supremum(y, t, j)
    ck = max(markov_gap(y["lag"]), markov_gap(ref["lag"])) if n == 2 else np.nan
    metrics = dict(
        exit_tv=tv(p, q).max(),
        history_gap=np.ptp((p - q).reshape(n, -1, n), axis=1).max(),
        survival=surv.max(),
        tail=surv[:, np.array(TIMES) >= 8].max(),
        joint=np.abs(y["early"] - ref["early"]).max(),
        corr=np.abs(y["corr"] - ref["corr"]).max() if n > 2 else np.nan,
        lag_tv=tv(y["lag"], ref["lag"]).max(),
        mfpt_log=np.abs(np.log(y["hit"][positive] / ref["hit"][positive])).max(),
        compose_tv=tv(y["lag"][:, LAGS.index(4)], y["split"]).max(),
        ck_tv=ck,
        coverage_error=np.abs(coverage - 0.95).max(),
        cif=cif,
        survival_sup=sup,
    )
    if metrics.keys() != LIMITS.keys() or not all(
        np.isfinite(v) for k, v in metrics.items() if k != ("corr" if n == 2 else "ck_tv")
    ):
        raise ValueError("missing or unresolved metric")
    return metrics, coverage
