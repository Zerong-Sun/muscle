"""Score all first observed exits using the sealed risk tables. Never fit on the answers."""

import numpy as np

from .experiment import intervals, runs, write_csv
from .predict import ARMS, SEEDS, distribution, key

METRICS = ("known_nll", "direction_nll", "brier", "wait_rmse_ps")
DETAIL = (
    "all_nll",
    "observed_mean_ps",
    "predicted_mean_ps",
    "coverage90",
    "width90_ps",
    "brier_0_4",
    "brier_0_8",
    "brier_1_6",
    "survival_bias_0_4",
    "survival_bias_0_8",
    "survival_bias_1_6",
)
NAMES = (*METRICS, *DETAIL)


def spells(target):
    """Record the entry and observed end or censor for every spell, including zero exposure."""
    t, pair = np.nonzero(target)
    entries = np.r_[np.zeros(target.shape[1], int), t + 1]
    ids = np.r_[np.arange(target.shape[1]), pair]
    order = np.lexsort((entries, ids))
    start, ids = entries[order], ids[order]
    exits = np.diff(ids, append=-1) == 0
    stop = np.where(exits, np.roll(start, -1), len(target))
    cause = np.where(exits, target[stop - 1, ids], 0)
    return np.column_stack([ids, start, stop, cause])


def one(table, x, y, starts, events, stride):
    prob = table[x]
    loss = -np.log(np.take_along_axis(prob, y[..., None], axis=-1)[..., 0])
    known = starts[:-1] > 0
    hit = known & (y > 0)
    nll = loss[known].mean()
    direction = (loss[hit] + np.log(prob[..., 1:].sum(-1)[hit])).mean()
    brier, bias, counts = [], [], []
    dt = 0.2 * stride
    for lag in (2, 4, 8):
        h = lag // stride
        # Eligibility uses only the entry time and fixed recording end, never its event outcome.
        keep = (events[:, 1] > 0) & (events[:, 1] + h <= len(y))
        i, entry, stop, cause = events[keep].T
        if not len(i):
            raise ValueError("no fully observable forecast horizon")
        counts.append(len(i))
        probs, mean = distribution(table, x[entry, i], np.zeros(len(i), int), h)
        until = stop - entry
        target = np.where(until <= h, cause, 0)
        brier.append(np.mean(np.sum((np.eye(3)[target] - probs[:, -1]) ** 2, axis=-1)))
        bias.append(np.mean(probs[:, -1, 0] - (target == 0)))
    # Restricted to 1.6 ps. At the horizon every still-at-risk interval is truncated.
    truth = np.minimum(until, h)
    cdf = 1 - probs[:, :, 0]
    lo = np.minimum(1 + (cdf < 0.05).sum(1), h)
    hi = np.minimum(1 + (cdf < 0.95).sum(1), h)
    values = (
        nll,
        direction,
        np.mean(brier),
        dt * np.sqrt(np.mean((mean - truth) ** 2)),
        loss.mean(),
        dt * truth.mean(),
        dt * mean.mean(),
        np.mean((truth >= lo) & (truth <= hi)),
        dt * np.mean(hi - lo),
        *brier,
        *bias,
    )
    if not np.isfinite(values).all():
        raise ValueError("undefined score")
    return dict(zip(NAMES, values, strict=True)), counts


def draws(parts, order):
    rng = np.random.default_rng(90210)
    n = 10000
    units = [p["test"] for p in parts.values()]
    # Shared training seed draw across domains. Whole replicas are the innermost path units.
    freq = np.zeros((n, len(order), 2))
    sampled = rng.integers(len(units), size=(n, len(units)))
    for k, domains in enumerate(units):
        ids = [order.index(d) for d in domains]
        row = np.repeat(np.where(sampled == k)[0], len(ids))
        domain = rng.choice(ids, len(row))
        reps = rng.integers(2, size=(len(row), 2))
        np.add.at(freq, (row[:, None], domain[:, None], reps), 1 / (len(units) * len(ids) * 2))
    seeds = np.eye(3)[rng.integers(3, size=(n, 3))].mean(1)
    return (freq[..., None] * seeds[:, None, None, :]).reshape(n, -1)


def aggregate(parts, raw, dest):
    avg, bootstrap, summary, domains, comparisons, failures = {}, {}, [], [], [], []
    order = [d for p in parts.values() for d in p["test"]]
    weights = draws(parts, order)
    for stride in (1, 2):
        by_arm = {}
        for arm in ARMS:
            a = np.array(
                [
                    [[[raw[stride, arm, d, r, s][m] for m in NAMES] for s in SEEDS] for r in (1, 2)]
                    for d in order
                ]
            )
            by_arm[arm] = a
            means = np.array(
                [a[[order.index(d) for d in p["test"]]].mean((0, 1, 2)) for p in parts.values()]
            )
            avg[arm] = means.mean(0)
            bootstrap[arm] = weights @ a.reshape(-1, len(NAMES))
            summary.append(dict(stride=stride, arm=arm, **dict(zip(NAMES, avg[arm], strict=True))))
            reps = np.indices((2, 2)).reshape(2, -1).T
            seeds = np.indices((3, 3, 3)).reshape(3, -1).T
            for d, v in zip(order, a, strict=True):
                sampled = v[reps[:, None, :, None], seeds[None, :, None, :]].mean((2, 3))
                for k, m in enumerate(METRICS):
                    lo, hi = np.quantile(sampled[:, :, k], [0.025, 0.975])
                    domains.append(
                        dict(
                            stride=stride,
                            arm=arm,
                            domain=d,
                            metric=m,
                            mean=v[:, :, k].mean(),
                            lo95=lo,
                            hi95=hi,
                        )
                    )
        for baseline in ARMS[1:]:
            delta = avg["G4"] - avg[baseline]
            paired = bootstrap["G4"] - bootstrap[baseline]
            upper = np.quantile(paired[:, :4], 1 - 0.05 / 4, axis=0)
            for k, m in enumerate(METRICS):
                diff = (by_arm["G4"] - by_arm[baseline])[..., k]
                lo, hi = np.quantile(paired[:, k], [0.025, 0.975])
                comparisons.append(
                    dict(
                        stride=stride,
                        baseline=baseline,
                        metric=m,
                        delta=delta[k],
                        lo95=lo,
                        hi95=hi,
                        upper95_simultaneous=upper[k],
                        joint_pass=int((upper < 0).all()),
                        regressions=int((diff > 0).sum()),
                        total=diff.size,
                    )
                )
                for domain, rep, seed in np.argwhere(diff > 0):
                    failures.append(
                        dict(
                            stride=stride,
                            baseline=baseline,
                            metric=m,
                            domain=order[domain],
                            replica=rep + 1,
                            seed=SEEDS[seed],
                            delta=diff[domain, rep, seed],
                        )
                    )
    for name, rows in (("summary", summary), ("paired", comparisons), ("domains", domains)):
        write_csv(dest / (name + ".csv"), rows)
    if failures:
        write_csv(dest / "failures.csv", failures)


def report(parts, tables, dest):
    raw, rows, records, targets = {}, [], [], {}
    for fold, part in parts.items():
        if set(part["test"]) & set(part["train"]):
            raise ValueError("mixed family")
        for stride in (1, 2):
            for d, rep, distance, base, local in runs(part["test"], stride):
                x, y, starts = intervals(distance, base, local)
                events = spells(y)
                targets[f"{d}__{rep}__{stride}"] = events.astype(np.int16)
                name = dict(fold=fold, domain=d, replica=rep, stride=stride)
                for arm in ARMS:
                    for seed in SEEDS:
                        values, counts = one(
                            tables[key(fold, stride, arm, seed)], x, y, starts, events, stride
                        )
                        rows.append(dict(**name, arm=arm, seed=seed, **values))
                        raw[stride, arm, d, rep, seed] = values
                entries = events[events[:, 1] > 0]
                records.append(
                    dict(
                        **name,
                        pairs=len(base),
                        intervals=y.size,
                        unknown_entry=len(base),
                        known_entry=len(entries),
                        exits=int((entries[:, 3] > 0).sum()),
                        right_censored=int((entries[:, 3] == 0).sum()),
                        zero_followup=int((entries[:, 1] == len(y)).sum()),
                        at_risk_intervals=int((starts[:-1] > 0).sum()),
                        horizon_0_4=counts[0],
                        horizon_0_8=counts[1],
                        horizon_1_6=counts[2],
                    )
                )
    np.savez_compressed(dest / "events.npz", **targets)
    write_csv(dest / "events.csv", records)
    write_csv(dest / "scores.csv", rows)
    aggregate(parts, raw, dest)
