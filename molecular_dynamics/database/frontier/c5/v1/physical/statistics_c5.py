"""Paired block statistics for a fixed-horizon binary observation."""

import math

import numpy as np

from .common import CFG, seed


def paired_u(d):
    """Independent draws within each row, common randomness within each pair."""
    d = np.asarray(d, dtype=float)
    if d.ndim != 2 or d.shape[1] < 2 or not np.isin(d, [-1, 0, 1]).all():
        raise ValueError("expected complete rectangular paired differences")
    n = d.shape[1]
    return (d.sum(1) ** 2 - np.square(d).sum(1)) / (n * (n - 1))


def conditional_p(d):
    """Conditional randomization given the discordance count in every block."""
    d = np.asarray(d, dtype=int)
    observed = int(np.square(d.sum(1)).sum())
    # n is constant, so the subtraction of sum(d^2) cancels under conditioning.
    dist = np.ones(1)
    for count in np.count_nonzero(d, axis=1):
        k = int(count)
        pmf = np.zeros(k * k + 1)
        for r in range(k + 1):
            pmf[(2 * r - k) ** 2] += math.comb(k, r) / 2**k
        dist = np.convolve(dist, pmf)
    return min(1.0, float(dist[observed:].sum()))


def binom_upper(k, n, tail):
    """Solve Pr[Binomial(n,p) <= k] = tail by monotone bisection."""
    if not 0 <= k <= n or n <= 0 or not 0 < tail < 1:
        raise ValueError("invalid binomial bounds")
    if k == n:
        return 1.0
    lo, hi = 0.0, 1.0
    for _ in range(60):
        p = (lo + hi) / 2
        value = math.fsum(math.comb(n, i) * p**i * (1 - p) ** (n - i) for i in range(k + 1))
        if value > tail:
            lo = p
        else:
            hi = p
    return hi


def signed_limits(d, comparisons=4):
    d = np.asarray(d)
    if d.size == 0 or not np.isin(d, [-1, 0, 1]).all():
        raise ValueError("invalid binary contrast")
    n = d.size
    tail = 0.05 / (4 * comparisons)

    def bound(k):
        return 1.0 - binom_upper(n - k, n, tail), binom_upper(k, n, tail)

    lp, up = bound(int(np.sum(d > 0)))
    lm, um = bound(int(np.sum(d < 0)))
    return lp - um, up - lm


def bootstrap(n):
    rng = np.random.default_rng(seed(50, 0, 0))
    return rng.multinomial(n, np.full(n, 1 / n), size=CFG["bootstrap"]) / n


def environment(group, x, y, reproducible):
    d = y - x
    u = paired_u(d)
    weights = bootstrap(len(u))
    lo, hi = np.quantile(weights @ u, [0.0125, 0.9875])
    lower, upper = CFG["support_gate"]
    rate = (x.mean() + y.mean()) / 2
    cap = (CFG["practical_rms_pp"] / 100) ** 2
    fail = []
    if not lower <= rate <= upper:
        fail.append("sparse")
    if np.ptp(u) == 0:
        fail.append("no_variation")
    if not reproducible:
        fail.append("repeat_mismatch")
    p = conditional_p(d)
    any_diff = int(np.any(d != 0, axis=1).sum())
    conservative = binom_upper(any_diff, len(u), 0.0125)
    result = dict(
        group=group,
        blocks=len(u),
        draws_per_block=d.shape[1],
        p0=x.mean(),
        p1=y.mean(),
        disagreements=int(np.sum(d != 0)),
        blocks_disagree=any_diff,
        naive=np.square(d.mean(1)).mean(),
        U=u.mean(),
        U_low=lo,
        U_high=hi,
        rms_pp=100 * np.sqrt(max(u.mean(), 0.0)),
        rms_low_pp=100 * np.sqrt(max(lo, 0.0)),
        rms_high_pp=100 * np.sqrt(max(hi, 0.0)),
        conservative_upper_pp=100 * np.sqrt(conservative),
        p_exact=p,
        p_bonferroni=min(1.0, 2 * p),
        difference="unknown" if fail else ("detected" if lo > 0 else "unresolved"),
        magnitude="unknown"
        if fail
        else ("within" if hi < cap else ("above" if lo > cap else "unresolved")),
        flags="|".join(fail),
    )
    return result, u


def bias(group, x, y):
    d = y - x
    lo, hi = signed_limits(d)
    block = bootstrap(len(d)) @ d.mean(1)
    b1, b2 = np.quantile(block, [0.025, 0.975])
    margin = CFG["mean_margin_pp"] / 100
    verdict = "unresolved"
    if max(abs(lo), abs(hi)) < margin:
        verdict = "within"
    if hi < -margin or lo > margin:
        verdict = "above"
    return dict(
        group=group,
        n=d.size,
        control_hits=int(x.sum()),
        variant_hits=int(y.sum()),
        gain=int((d > 0).sum()),
        loss=int((d < 0).sum()),
        control_pp=100 * x.mean(),
        variant_pp=100 * y.mean(),
        delta_pp=100 * d.mean(),
        low_pp=100 * lo,
        high_pp=100 * hi,
        boot95_low_pp=100 * b1,
        boot95_high_pp=100 * b2,
        disagreement_pp=100 * np.mean(d != 0),
        magnitude=verdict,
        single_factor=group != "protocol_bundle",
        valid_state_clock=False,
    )
