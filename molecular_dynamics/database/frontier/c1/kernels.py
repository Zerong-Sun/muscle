"""C1 samplers for the synthetic target. No truth labels enter an estimator."""
import math

import numpy as np

METHODS = ("local", "direct", "delayed", "is", "balanced", "bridge",
           "no_reverse", "no_jac", "screen_only", "missing", "thin")
CHAINS = {"local", "direct", "delayed", "no_reverse", "no_jac", "screen_only"}
BAD = {"no_reverse", "no_jac", "screen_only", "missing", "thin"}
BETAS = (.25, .4, .6, .8, 1.)
WALKERS, WARM = 32, 64
BUDGETS, SYSTEMS, REPS, ROOT = (1024, 4096, 16384), (2, 4), 32, 307231
BASE = math.log(2 * math.pi) / 2


def position(z):
    return z + .8 * (1 - np.cos(.5 * z))


def jac(z):
    return 1 + .4 * np.sin(.5 * z)


def logmix(z, m, right=.25, width=1.):
    left = math.log1p(-right) - .5 * ((z + m) / width) ** 2
    other = math.log(right) - .5 * ((z - m) / width) ** 2
    return np.logaddexp(left, other) - BASE - math.log(width)


def logq(z, m, right=.08):
    return logmix(z, m, right, 1.12)


def proposal(rng, size, m, right=.08):
    return np.where(rng.random(size) < right, m, -m) + 1.12 * rng.standard_normal(size)


def rough(z, m):
    # Approximate target: nearest component with a deliberately biased prior.
    return np.where(z >= 0, math.log(.115), math.log(.885)) - .5 * (np.abs(z) - m) ** 2


def tempered(z, m, beta):
    # Density in z for a physical temperature proportional to 1/beta.
    return beta * logmix(z, m) + (1 - beta) * np.log(jac(z))


def logscore(method, z, m):
    # MH score in the proposal's reference measure.
    if method == "local":
        return logmix(z, m)
    if method == "screen_only":
        return rough(z, m) - logq(z, m)
    if method == "no_reverse":
        return logmix(z, m) - np.log(jac(z))
    val = logmix(z, m) - logq(z, m)
    return val - np.log(jac(z)) if method == "no_jac" else val


def normalize(log_weights):
    w = np.exp(log_weights - log_weights.max())
    return w / w.sum()


def counts():
    return dict(proposed=0, stage1=0, accepted=0, ab=0, ba=0, attempt_ab=0,
                attempt_ba=0, target_calls=0, discarded=0, raw_draws=0)


def add_transitions(c, x, y, first, accept):
    ab = (x < 0) & (y >= 0)
    ba = (x >= 0) & (y < 0)
    c["proposed"] += len(x)
    c["stage1"] += np.count_nonzero(first)
    c["accepted"] += np.count_nonzero(accept)
    c["attempt_ab"] += np.count_nonzero(ab)
    c["attempt_ba"] += np.count_nonzero(ba)
    c["ab"] += np.count_nonzero(ab & accept)
    c["ba"] += np.count_nonzero(ba & accept)


def metropolis(rng, method, m, n):
    c = counts()
    t = n // WALKERS
    size = WARM + t, WALKERS
    x = proposal(rng, WALKERS, m)
    local, delay = method == "local", method == "delayed"
    first_rule = "screen_only" if delay else method
    current = logscore(first_rule, x, m)
    c["raw_draws"] = WALKERS + np.prod(size).item()
    c["discarded"] = WALKERS * (1 + WARM)
    c["target_calls"] = 0 if method == "screen_only" else WALKERS
    if local:
        batches = 2 * rng.standard_normal(size)
    else:
        batches = proposal(rng, size, m)
        trial = logscore(first_rule, batches, m)
    lu = np.log(rng.random(size))
    if delay:
        lv = np.log(rng.random(size))
        residual = logmix(x, m) - rough(x, m)
    path = np.empty((t, WALKERS))
    for i, row in enumerate(batches):
        y = x + row if local else row
        s = logmix(y, m) if local else trial[i]
        passed = lu[i] < s - current
        if delay:
            # The expensive density is genuinely evaluated on survivors only.
            sub = y[passed]
            c["target_calls"] += len(sub)
            correction = logmix(sub, m) - rough(sub, m)
            accepted2 = lv[i, passed] < correction - residual[passed]
            accept = passed.copy()
            accept[passed] = accepted2
            residual[accept] = correction[accepted2]
        else:
            accept = passed
        if i >= WARM:
            add_transitions(c, x, y, passed, accept)
        current = np.where(accept, s, current)
        x = np.where(accept, y, x)
        if i >= WARM:
            path[i - WARM] = x
    if method != "screen_only" and not delay:
        c["target_calls"] += batches.size
    return path.ravel(), np.full(n, 1 / n), c, []


def importance(rng, method, m, n):
    c, stages = counts(), []
    if method == "missing":
        # Conditional target as a counterexample: perfect within-support ESS.
        accepted = []
        total = 0
        while total < n:
            num = int((n - total) * 1.4) + 8
            z = rng.standard_normal(num) + np.where(rng.random(num) < .25, m, -m)
            selected = z[z < 0]
            accepted.append(selected)
            total += selected.size
            c["raw_draws"] += num
        c["discarded"] = c["raw_draws"] - n
        return np.concatenate(accepted)[:n], np.full(n, 1/n), c, stages

    right = {"thin": .001, "balanced": .5}.get(method, .08)
    if method == "balanced":
        z = np.repeat([-m, m], n // 2) + 1.12 * rng.standard_normal(n)
    else:
        z = proposal(rng, n, m, right)
    c["raw_draws"] = c["target_calls"] = n
    start = logq(z, m, right)
    if method != "bridge":
        return z, normalize(logmix(z, m) - start), c, stages

    lp, lj = logmix(z, m), np.log(jac(z))
    lw = np.zeros(n)
    for beta in BETAS:
        before = beta * lp + (1 - beta) * lj
        lw += before - start
        w = normalize(lw)
        stage = counts()
        if beta < 1:
            y = z + (2 / math.sqrt(beta)) * rng.standard_normal(n)
            py, jy = logmix(y, m), np.log(jac(y))
            after = beta * py + (1 - beta) * jy
            accept = np.log(rng.random(n)) < after - before
            add_transitions(stage, z, y, accept, accept)
            z = np.where(accept, y, z)
            lp = np.where(accept, py, lp)
            lj = np.where(accept, jy, lj)
            start = np.where(accept, after, before)
            stage["raw_draws"] = stage["target_calls"] = n
            for k in c:
                c[k] += stage[k]
        stages.append(dict(beta=beta, kish=1 / np.dot(w, w), maximum=w.max(), **stage))
    return z, w, c, stages


def sample(method, m, n, rep):
    # Related proposals share random numbers within a repeat. All repeats independent.
    seed = [ROOT, m, n, rep]
    rng = np.random.default_rng(seed)
    if method in CHAINS:
        return metropolis(rng, method, m, n)
    return importance(rng, method, m, n)


def diagnose(method, m, z, w):
    b = z >= 0
    pb = w @ b
    tail = w @ (np.abs(z) >= m + 1)
    xavg = w @ position(z) / (m + 1)
    kish = 1 / (w @ w)
    each = [w[mask].sum() ** 2 / (w[mask] @ w[mask]) if mask.any() else 0.
            for mask in (b, ~b)]
    if method in CHAINS:
        # Variance of the mean across independent whole chains includes all lags.
        variance = b.reshape(-1, WALKERS).mean(0).var(ddof=1) / WALKERS
    else:
        # Self-normalized importance influence, with fixed-stratum centering.
        strata = 2 if method == "balanced" else 1
        influence = (w * (b - pb)).reshape(strata, -1)
        variance = influence.var(axis=1, ddof=1).sum() * influence.shape[1]
    ess = min(len(w), pb * (1 - pb) / variance) if variance > 0 else 0.
    return dict(pb=pb, tail=tail, xavg=xavg, kish=kish, kish_frac=kish / len(w),
                max_weight=w.max(), min_state_ess=min(each), occ_ess=ess,
                n_b=int(b.sum()), occ_se=math.sqrt(variance))
