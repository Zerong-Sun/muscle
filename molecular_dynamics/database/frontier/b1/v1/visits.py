"""B1 two-core visits and finite-window diagnostics. See VISITS.md for estimands."""

import math
from functools import cache
from itertools import combinations_with_replacement

import numpy as np

MAX_LAG_TIME = 40
MIN_PAIRS = 20
MIN_SEGMENTS = 2


def label(q, core, buffer, min_frames, dt):
    """Label a single unbroken trace. Intervals are [start, stop), indices zero-based."""
    q = np.asarray(q, dtype=float)
    if q.ndim != 1 or not q.size or not np.isfinite(q).all():
        raise ValueError("Expected one nonempty finite trace")
    if not np.isfinite([core, buffer, dt]).all() or not (0 <= buffer < core and dt > 0):
        raise ValueError("Require finite 0 <= buffer < core and positive frame interval")
    if not isinstance(min_frames, (int, np.integer)) or min_frames < 1:
        raise ValueError("Expected a positive integer for min_frames")
    min_frames = int(min_frames)
    labels = np.full(len(q), -1, dtype=np.int8)
    rows = []
    active, pending, count = -1, -1, 0
    seen = set()

    def finish(stop):
        right = stop == len(q)
        labels[start:stop] = active
        rows.append(
            dict(
                state=active,
                start=start,
                confirmed=start + min_frames - 1,
                stop=stop,
                left_censored=start == 0,
                right_censored=right,
                duration=float((stop - start - int(right)) * dt),
                revisit=active in seen and rows[-1]["state"] != active,
            )
        )
        seen.add(active)

    for i, x in enumerate(q):
        if active != -1:
            if (active == 0 and x < -buffer) or (active == 1 and x > buffer):
                continue
            # The exit observation can also begin a run in the opposite core.
            finish(i)
            active = -1
        side = 0 if x <= -core else 1 if x >= core else -1
        if side == -1:
            pending, count = -1, 0
            continue
        count = count + 1 if pending == side else 1
        pending = side
        if count == min_frames:
            active, start = side, i - min_frames + 1
            pending, count = -1, 0
    if active != -1:
        finish(len(q))
    return labels, rows


@cache
def _bootstrap(n):
    """Group all n**n ordered draws by counts. First row is the original sample."""
    if not 1 <= n <= 6:
        raise ValueError("B1 v1 enumerates one to six whole replicas")
    draws = combinations_with_replacement(range(n), n)
    counts = np.array([np.bincount(draw, minlength=n) for draw in draws])
    multiplicities = [
        math.factorial(n) // math.prod(math.factorial(i) for i in row) for row in counts
    ]
    return np.vstack((np.ones(n, dtype=int), counts)), np.array(multiplicities)


def _median(visits, weights):
    """Kaplan–Meier median. Tied censors stay at risk for that time's exits."""
    known = [(i, v) for i, v in visits if not v["left_censored"]]
    if not known:
        return np.full(len(weights), np.nan)
    times, indices = np.unique([v["duration"] for i, v in known], return_inverse=True)
    counts = np.zeros((weights.shape[1], len(times)), dtype=int)
    exits = np.zeros_like(counts)
    for (i, visit), j in zip(known, indices, strict=True):
        counts[i, j] += 1
        exits[i, j] += int(not visit["right_censored"])
    risk = weights @ counts[:, ::-1].cumsum(axis=1)[:, ::-1]
    survival = np.cumprod(1 - (weights @ exits) / np.maximum(1, risk), axis=1)
    hit = survival <= 0.5 + 1e-14
    return np.where(hit.any(axis=1), times[hit.argmax(axis=1)], np.nan)


def _relaxation(qs, visits, weights, dt):
    """First resolvable 1/e crossing of within-visit, paired Pearson correlation."""
    result = np.full(len(weights), np.nan)
    ids = np.zeros(qs.shape, dtype=int)
    for k, (i, v) in enumerate(visits, 1):
        ids[i, v["confirmed"] : v["stop"]] = k
    if len(visits) < MIN_SEGMENTS:
        return result
    qs = qs - qs[ids != 0].mean()
    active = np.ones(len(weights), dtype=bool)
    # Duplicating a trace in a bootstrap draw cannot create new data support.
    selected = (weights > 0).astype(int)
    for lag in range(1, 1 + min(qs.shape[1] - 1, math.floor(MAX_LAG_TIME / dt))):
        paired = (ids[:, :-lag] != 0) & (ids[:, :-lag] == ids[:, lag:])
        first = paired.copy()
        first[:, 1:] &= ids[:, 1:-lag] != ids[:, : -lag - 1]
        pairs = paired.sum(axis=1)
        active &= (selected @ pairs >= MIN_PAIRS) & (selected @ first.sum(axis=1) >= MIN_SEGMENTS)
        if not active.any():
            break
        x, y = qs[:, :-lag] * paired, qs[:, lag:] * paired
        n = np.maximum(weights @ pairs, 1)
        sx, sy = weights @ x.sum(axis=1), weights @ y.sum(axis=1)
        xx = weights @ (x * x).sum(axis=1)
        yy = weights @ (y * y).sum(axis=1)
        vx, vy = xx - sx * sx / n, yy - sy * sy / n
        xy = weights @ (x * y).sum(axis=1) - sx * sy / n
        # Zero variance or cancellation makes this lag unresolved, never "fast".
        active &= (vx > 1e-12 * xx) & (vy > 1e-12 * yy)
        crossed = active & (xy <= np.sqrt(np.maximum(0, vx * vy)) / math.e)
        result[crossed] = lag * dt
        active &= ~crossed
        if not active.any():
            break
    return result


def _interval(draws, mass):
    """Descriptive 95% range. Never silently renormalize over successful draws."""
    valid = np.isfinite(draws)
    fraction = float(mass[valid].sum() / mass.sum())
    if fraction <= 0.975 or mass.sum() < 27:  # n**n for n >= 3
        return None, None, fraction
    lower = np.where(valid, draws, 0)
    upper = np.where(valid, draws, np.inf)

    def quantile(series, p):
        order = np.argsort(series)
        k = np.searchsorted(mass[order].cumsum(), p * mass.sum())
        return float(series[order[k]])

    return quantile(lower, 0.025), quantile(upper, 0.975), fraction


def summarize(qs, labels, rows, dt):
    """Pool visits within one condition, resampling complete replicas as units."""
    qs, labels = np.asarray(qs, dtype=float), np.asarray(labels)
    if qs.ndim != 2 or labels.shape != qs.shape or len(rows) != len(qs):
        raise ValueError("Expected matching replica by frame arrays and one log per replica")
    if not np.isfinite(qs).all() or not np.isfinite(dt) or dt <= 0:
        raise ValueError("Expected finite coordinates and a positive frame interval")
    weights, mass = _bootstrap(len(rows))
    expected = np.full(qs.shape, -1, dtype=np.int8)
    grouped = [[], []]
    for i, trace in enumerate(rows):
        previous = 0
        for v in trace:
            a, b, s = v["start"], v["stop"], v["state"]
            if s not in (0, 1) or not previous <= a <= v["confirmed"] < b <= qs.shape[1]:
                raise ValueError("Invalid or overlapping visits")
            if v["left_censored"] != (a == 0) or v["right_censored"] != (b == qs.shape[1]):
                raise ValueError("Inconsistent censoring")
            if not math.isclose(v["duration"], (b - a - int(v["right_censored"])) * dt):
                raise ValueError("Inconsistent duration or frame interval")
            expected[i, a:b] = s
            grouped[s].append((i, v))
            previous = b
    if not np.array_equal(labels, expected):
        raise ValueError("Labels disagree with visits")

    result = []
    for state, visits in enumerate(grouped):
        complete = [(i, v) for i, v in visits if not v["left_censored"] and not v["right_censored"]]
        returns = [i for i, v in visits if v["revisit"]]
        info = dict(
            state=state,
            n_events=len(visits),
            n_exits=len(complete),
            n_observed_exits=sum(not v["right_censored"] for i, v in visits),
            n_left=sum(v["left_censored"] for i, v in visits),
            n_right=sum(v["right_censored"] for i, v in visits),
            n_revisits=len(returns),
            n_replicas=len({i for i, v in visits}),
            n_exit_replicas=len({i for i, v in complete}),
            n_return_replicas=len(set(returns)),
        )
        dwell = _median(visits, weights)
        relax = _relaxation(qs, visits, weights, dt)
        for name, estimates in (("dwell", dwell), ("relaxation", relax), ("ratio", dwell / relax)):
            point = float(estimates[0]) if np.isfinite(estimates[0]) else None
            lo, hi, coverage = _interval(estimates[1:], mass)
            info[name] = point
            info[name + "_low"] = lo if point is not None else None
            info[name + "_high"] = hi if point is not None else None
            info[name + "_valid_fraction"] = coverage
        result.append(info)
    return result
