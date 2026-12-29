"""Calibration and independent review. Inputs are immutable forecasts and fresh launches."""

import numpy as np
from c3_shared import AGES, CONDITIONAL, MIN_OBS, THRESHOLDS
from design import BOOT, REPS, TEST, TIMES
from measure import evaluate, markov_gap, reference_stats, tv


def residual(y, raw, age):
    """At each entrance, compare both sides of every empirical jump and infinity."""
    c, _, n = y["rates"].shape
    t, j = [raw[k + str(age)].reshape(c, TEST) for k in ("t", "j")]
    order = t.argsort(1)
    t, j = (np.take_along_axis(a, order, axis=1) for a in (t, j))
    if np.any(np.diff(t, axis=1) <= 0):
        raise ValueError("conditional times must be continuous")
    cut = np.maximum(y["cuts"][:, None] - age, 0)
    a, b = y["rates"].sum(2).T[:, :, None]
    p = y["rates"][:, 0] / a
    q = y["rates"][:, 1] / b
    before = -np.expm1(-a * np.minimum(t, cut))
    after = -np.exp(-a * cut) * np.expm1(-b * np.maximum(t - cut, 0))
    exit_p = p + np.exp(-a * cut) * (q - p)
    exit_obs = np.column_stack([(j == k).mean(1) for k in range(n)])

    def gap(pred, hit, endpoint):
        right = hit.cumsum(1) / TEST
        return np.maximum.reduce(
            [
                np.abs(right - pred).max(1),
                np.abs(right - hit / TEST - pred).max(1),
                np.abs(right[:, -1] - endpoint),
            ]
        )

    sup = gap(before + after, np.ones_like(t), 1.0)
    cif = np.max(
        [
            gap(before * p[:, k, None] + after * q[:, k, None], j == k, exit_p[:, k])
            for k in range(n)
        ],
        axis=0,
    )
    grid = np.asarray([x for x in TIMES if x >= 8])
    survival = np.exp(-a * np.minimum(grid, cut) - b * np.maximum(grid - cut, 0))
    empirical = np.column_stack([(t > h).mean(1) for h in grid])
    return dict(
        exit=tv(exit_p, exit_obs),
        survival=sup,
        cif=cif,
        tail=np.max(np.abs(survival - empirical), axis=1),
    )


def measure(key, group, rep, ctx, y, raw):
    """All launches are evaluated, including models that failed calibration."""
    meta = dict(
        group=group,
        repeat=rep,
        id=key,
        choice=str(y["choice"]),
        kind=str(y["kind"]) if y["ok"] else "",
        ok=bool(y["ok"]),
    )
    result = dict(**meta, coverage=None, **dict.fromkeys(THRESHOLDS))
    by_age, curves = [], []
    if not y["ok"]:
        return result, by_age, curves
    ref = reference_stats(raw, ctx)
    loss, cover = evaluate(y, ref, raw)
    # A state-only constant-rate declaration also implies CK in a three-state chain.
    if meta["choice"] == "pooled" and meta["kind"] == "constant":
        loss["ck_tv"] = max(markov_gap(y["lag"]), markov_gap(ref["lag"]))
    else:
        loss["ck_tv"] = np.nan
    result.update(loss, coverage=cover.mean())
    for i, age in enumerate(AGES[1:], 1):
        err = residual(y, raw, age)
        for k in range(len(ctx)):
            support = int(y["support"][i, k])
            failures = [name for name, limit in CONDITIONAL.items() if err[name][k] > limit]
            if support < MIN_OBS:
                failures.append("support")
            by_age.append(
                dict(
                    group=group,
                    repeat=rep,
                    id=key,
                    entry=k,
                    age=age,
                    support=support,
                    **{m: e[k] for m, e in err.items()},
                    fail="|".join(failures),
                )
            )
    for k in range(len(ctx)):
        for h, t in enumerate(TIMES):
            curves.append(
                dict(
                    group=group,
                    repeat=rep,
                    id=key,
                    entry=k,
                    time=t,
                    pred=y["survival"][k, h],
                    observed=ref["survival"][k, h],
                )
            )
    return result, by_age, curves


def family(group):
    return {"double": 0, "outside": 0, "triple": 1, "memory": 2}[
        group.partition("/")[0].split("_")[0]
    ]


def paired_scores(trials, seed):
    """One max-t family over all fully observed groups. Never resample individual frames."""
    weights = [
        np.random.default_rng([seed, i]).multinomial(REPS, np.full(REPS, 1 / REPS), size=BOOT)
        / REPS
        for i in range(3)
    ]
    keys = sorted({r["group"] for r in trials})
    groups = {
        key: sorted((r for r in trials if r["group"] == key), key=lambda r: r["repeat"])
        for key in keys
    }
    stats = []
    maxima = np.full(BOOT, -np.inf)
    for group, items in groups.items():
        if [r["repeat"] for r in items] != list(range(REPS)):
            raise ValueError("incomplete repeats")
        if not all(r["ok"] for r in items):
            continue
        w = weights[family(group)]
        for metric, limit in THRESHOLDS.items():
            values = np.array([r[metric] for r in items])
            if metric == "ck_tv":
                if np.isnan(values).all():
                    continue
                # No Markov claim means zero *gated loss*, not zero measured error.
                values = np.nan_to_num(values, nan=0)
            if metric == "corr" and family(group) == 0:
                continue
            if not np.isfinite(values).all():
                raise ValueError("incomplete scores")
            base = group.partition("/")[0] + "/n1536"
            samples = w @ values
            se = values.std(ddof=1) / np.sqrt(REPS)
            if se > 1e-12:
                maxima = np.maximum(maxima, (values.mean() - samples) / se)
            diff = lo = hi = None
            if base in groups and group != base and metric != "ck_tv":
                d = values - np.array([r[metric] for r in groups[base]])
                if np.isfinite(d).all():
                    diff = d.mean()
                    lo, hi = np.quantile(w @ d, [0.025, 0.975])
            stats.append(
                dict(
                    group=group,
                    metric=metric,
                    mean=values.mean(),
                    se=se,
                    lower=np.quantile(samples, 0.025),
                    upper=np.quantile(samples, 0.975),
                    limit=limit,
                    delta_full=diff,
                    delta_low=lo,
                    delta_high=hi,
                )
            )
    critical = np.quantile(maxima, 0.95)
    if not np.isfinite(critical):
        raise ValueError("no variable metrics")
    for row in stats:
        row["upper95"] = row["mean"] + critical * row["se"]
        row["passed"] = bool(row["upper95"] <= row["limit"])
    return stats


def decision(failed):
    if {"exit_tv", "history_gap", "insufficient_evidence"} & set(failed):
        return "abstain"
    return "exit_only" if failed else "joint"


def decide(trials, by_age, scores):
    eligible = {}
    for row in by_age:
        if not row["fail"]:
            eligible.setdefault((row["group"], row["repeat"]), []).append(
                [row["age"], row["entry"]]
            )
    plan = {}
    for r in trials:
        group = r["group"]
        items = [s for s in scores if s["group"] == group]
        rejected = [s["metric"] for s in items if not s["passed"]]
        if not items:
            rejected = ["insufficient_evidence"]
        individual = [m for m, d in THRESHOLDS.items() if r["ok"] and r[m] > d]
        mode = decision(rejected + individual)
        index = (group, r["repeat"])
        plan.setdefault(group, []).append(
            dict(
                repeat=r["repeat"],
                id=r["id"],
                group_failed=rejected,
                trial_failed=individual if r["ok"] else [r["choice"]],
                mode=mode,
                residual=eligible.get(index, []) if mode == "joint" else [],
            )
        )
    for trials in plan.values():
        trials.sort(key=lambda x: x["repeat"])
    return plan
