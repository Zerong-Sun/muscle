"""Independent synthetic records. Holdouts are generated only after freezing."""

import benchmark
import numpy as np
from kernel import occupancy
from protocol import CURVE, CUT, LAGS, N_TEST, N_TRAIN, N_UNKNOWN, SYSTEMS, contexts, rng


def observations(case, run):
    """Administrative cutoff independent of trajectory. Never expose latent durations."""
    r = rng(case, run, 1)
    ctx = contexts(SYSTEMS[case])
    hazard = benchmark.rates(case, ctx)
    shape = (len(ctx), N_TRAIN + N_UNKNOWN)
    known = np.ones(shape, dtype=bool)
    known[:, N_TRAIN:] = False
    wait, dest = benchmark.draw(r, np.repeat(hazard, N_TRAIN, axis=0))
    # Additional first fragments start at independent uniform offsets in [0,4].
    # Keep only visits still alive at that offset. Discard the unknown age.
    residual = np.empty((len(ctx), N_UNKNOWN))
    other = np.empty_like(residual, dtype=int)
    for k, h in enumerate(hazard):
        collected = 0
        while collected < N_UNKNOWN:
            t, j = benchmark.draw(r, np.repeat(h[None], 512, axis=0))
            t -= r.uniform(0, 4, len(t))
            take = np.flatnonzero(t > 0)[: N_UNKNOWN - collected]
            part = slice(collected, collected + len(take))
            residual[k, part], other[k, part] = t[take], j[take]
            collected += len(take)
    t = np.column_stack((wait.reshape(len(ctx), -1), residual))
    j = np.column_stack((dest.reshape(len(ctx), -1), other))
    cutoff = r.choice([1.0, 10.0], size=shape, p=[0.35, 0.65])
    return dict(
        duration=np.minimum(t, cutoff), dest=np.where(t <= cutoff, j, -1).astype("i1"), known=known
    )


def launches(case, run, dev=None):
    n = SYSTEMS[case]
    ctx = contexts(n)
    source = rng(case, run, 4) if dev is None else rng(case, run, 0, dev)
    starts = np.repeat(np.arange(len(ctx)), N_TEST)
    t, j, x, h = benchmark.rollout(source, benchmark.rates(case, ctx), ctx, starts, LAGS, n - 1)
    return dict(wait=t, dest=j.astype("i1"), snapshots=x.astype("i1"), hit=h)


def empirical(case, raw):
    n = SYSTEMS[case]
    ctx = contexts(n)
    c = len(ctx)
    t, j, x, h = (raw[key] for key in ("wait", "dest", "snapshots", "hit"))
    t, j = t.reshape(c, -1), j.reshape(c, -1)
    forward = j == (np.array(ctx)[:, :1] + 1) % n
    corr = np.full(c, np.nan)
    if n > 2:
        corr = ((t - t.mean(1, keepdims=True)) * forward).mean(1) / (t.std(1) * forward.std(1))
    return dict(
        exit=np.stack([(j == i).mean(1) for i in range(n)], axis=1),
        early=np.stack([((j == i) & (t < CUT)).mean(1) for i in range(n)], axis=1),
        survival=np.stack([(t > a).mean(1) for a in CURVE], axis=1),
        mean=t.mean(1),
        corr=corr,
        hit=h.reshape(c, -1).mean(1),
        lag=occupancy(x, c, n),
    )
