"""Simulation of anonymous paired rankings. No biological inputs or model fitting."""

import json
import math
from collections import Counter
from functools import lru_cache

import numpy as np

SEED = 20261213
TRIALS = 10000
SIZES = (4, 5, 6, 8, 12, 16, 24)
REPEATS = (1, 2, 4)
# correlation with latent value, random error SD, persistent group bias, rounding unit
SCENARIOS = {
    "moderate": (0.60, 1.0, 0.0, 0.0),
    "weak": (0.35, 1.0, 0.0, 0.0),
    "strong": (0.80, 1.0, 0.0, 0.0),
    "low_noise": (0.60, 0.25, 0.0, 0.0),
    "rounded": (0.60, 1.0, 0.0, 0.5),
    "batch": (0.60, 1.0, 1.0, 0.0),
}


@lru_cache(None)
def _interleave(a, b):
    """Number of binary words by inversions when inserting b equal larger values."""
    if a == 0 or b == 0:
        return (1,)
    # Final item is larger, or smaller with all b larger ones before it.
    counts = list(_interleave(a, b - 1)) + [0] * a
    for k, v in enumerate(_interleave(a - 1, b)):
        counts[b + k] += v
    return tuple(counts)


@lru_cache(None)
def _hist(sizes):
    """Exact tie-conditional counts, over uniformly permuted multiset labels."""
    total = 0
    pdf = (1,)
    for count in sizes:
        part = _interleave(total, count)
        vals = [0] * (len(pdf) + len(part) - 1)
        for i, x in enumerate(pdf):
            for j, y in enumerate(part):
                vals[i + j] += x * y
        pdf = tuple(vals)
        total += count
    return pdf


@lru_cache(None)
def _critical(sizes, denominator=20):
    counts = _hist(sizes)
    total = sum(counts)
    cum = 0
    for k, v in enumerate(counts):
        cum += v
        if cum * denominator > total:
            return k - 1
    raise ValueError("Invalid size vector or significance level")


def _pairs(n):
    return np.triu_indices(n, 1)


def _score(pred, observed):
    i, j = _pairs(observed.shape[1])
    delta = (pred[:, i] - pred[:, j]) * (observed[:, i] - observed[:, j])
    bad = (delta < 0).sum(axis=1)
    untied = (delta != 0).sum(axis=1)
    return bad, untied


def _simulate(n, r, name, trials, seed):
    corr, noise, bias, step = SCENARIOS[name]
    rng = np.random.default_rng(seed)
    shape = (trials, n)
    x = rng.normal(size=shape)
    predictor = corr * x + math.sqrt(1 - corr**2) * rng.normal(size=shape)
    # Same truth for two scores. Comparator has 0.15 lower latent correlation.
    c = corr - 0.15
    weaker = c * x + math.sqrt(1 - c * c) * rng.normal(size=shape)
    # Independent group assignment; bias persists across averaged repeated readings.
    group = rng.choice([-1.0, 1.0], size=shape)
    y = x + (noise / math.sqrt(r)) * rng.normal(size=shape) + bias * group
    if step:
        y = np.rint(y / step) * step
        cut = np.fromiter((_critical(tuple(sorted(Counter(row).values()))) for row in y), int)
    else:
        cut = _critical((1,) * n)
    bad, usable = _score(predictor, y)
    second, _ = _score(weaker, y)
    ok = usable > 0
    hit = float(np.mean(bad <= cut))
    return dict(
        scenario=name,
        n=n,
        repeats=r,
        readings=2 * n * r,
        detection=hit,
        mc_se=math.sqrt(hit * (1 - hit) / trials),
        mean_concordance=float(np.mean(1 - bad[ok] / usable[ok])) if ok.any() else None,
        tie_share=float(1 - usable.mean() / math.comb(n, 2)),
        no_contrast=float(np.mean(~ok)),
        reversed_direction=float(np.mean(2 * bad > usable)),
        better_than_comparator=float(np.mean(bad < second)),
        equal_to_comparator=float(np.mean(bad == second)),
        worse_than_comparator=float(np.mean(bad > second)),
    )


def _null(n, trials, seed):
    rng = np.random.default_rng(seed)
    outcomes = rng.normal(size=(trials, n))
    wrong = np.column_stack(
        [_score(rng.normal(size=outcomes.shape), outcomes)[0] for _ in range(5)]
    )
    hist = _hist((1,) * n)

    def size(k):
        return sum(hist[: k + 1]) / sum(hist)

    one = _critical((1,) * n)
    adj = _critical((1,) * n, 100)
    return dict(
        n=n,
        min_correct=math.comb(n, 2) - one,
        exact_single=size(one),
        exact_any_five=1 - (1 - size(one)) ** 5,
        exact_bonferroni=1 - (1 - size(adj)) ** 5,
        single=float(np.mean(wrong[:, 0] <= one)),
        any_five=float(np.mean(wrong.min(axis=1) <= one)),
        bonferroni=float(np.mean(wrong.min(axis=1) <= adj)),
    )


def _blocked_null(n, trials, seed):
    """A common block shift is unrelated to either independent latent variable."""
    if n % 4:
        raise ValueError("Four equal groups required")
    rng = np.random.default_rng(seed)
    width = n // 4
    shape = (trials, n)
    shared = np.repeat(rng.normal(size=(trials, 4)), width, axis=1)
    x = shared + rng.normal(size=shape)
    y = shared + rng.normal(size=shape)
    naive = _score(x, y)[0]
    blocked = _score(x.reshape(-1, width), y.reshape(-1, width))[0].reshape(-1, 4).sum(axis=1)
    hist = np.array(_hist((1,) * width), dtype=object)
    counts = np.array([1], dtype=object)
    for _ in range(4):
        counts = np.convolve(hist, counts)
    threshold = next(i for i, k in enumerate(np.cumsum(counts)) if 20 * k > sum(counts)) - 1
    return dict(
        n=n,
        groups=4,
        pooled_rejection=float(np.mean(naive <= _critical((1,) * n))),
        within_group_rejection=float(np.mean(blocked <= threshold)),
        exact_within_group=float(sum(counts[: threshold + 1]) / sum(counts)),
    )


def run_audit():
    grid = [
        _simulate(n, r, s, TRIALS, [SEED, n, r, i])
        for i, s in enumerate(SCENARIOS)
        for n in SIZES
        for r in REPEATS
    ]
    null = [_null(n, TRIALS, [SEED, 0, n]) for n in SIZES]
    return dict(
        seed=SEED,
        trials_per_cell=TRIALS,
        scenarios=SCENARIOS,
        parameters=["latent_correlation", "random_sd", "persistent_group_shift", "rounding_unit"],
        assumptions="IID normal truth; independent Gaussian errors conditional on truth; "
        "one-sided exact inversions conditional on outcome ties, alpha=0.05. "
        "Comparator latent correlation 0.15 lower. Two reported values per paired reading. "
        "Five independent null scores for multiplicity. No empirical power claim.",
        grid=grid,
        shared_nuisance=[_blocked_null(n, TRIALS, [SEED, 1, n]) for n in (12, 16, 24)],
        null=null,
    )


if __name__ == "__main__":
    print(json.dumps(run_audit(), indent=2, allow_nan=False))
