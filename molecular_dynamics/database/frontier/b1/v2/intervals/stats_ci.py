"""Summaries and paired uncertainty across independent repeats. No frame bootstrap."""

import math

import numpy as np


def width(pair):
    return pair[1] - pair[0] if pair[0] is not None else None


def average(x):
    v = [z for z in x if z is not None]
    return round(float(np.mean(v)), 6) if v else None


def interval_count(flags):
    n = len(flags)
    hits = sum(flags)
    if not n:
        return None, None
    z = 1.95996398454
    rad = z * math.sqrt(hits * (n - hits) / n + z * z / 4) / (n + z * z)
    mid = (hits + z * z / 2) / (n + z * z)
    return round(mid - rad, 6), round(mid + rad, 6)


def covers(bounds, value):
    return bounds[0] is not None and bounds[0] <= value <= bounds[1]


def dev_settings(groups, cfg):
    """Maximize finite paired output; once >= target, prefer smaller mean relative width."""
    by_scheme = {}
    for rows in groups.values():
        by_scheme.setdefault(rows[0]["frames"], []).extend(rows)
    chosen, grid = {}, []
    for frames, rows in by_scheme.items():
        scores = []
        for k in cfg["slots_per_panel"]:
            ranges = [[s[f"k{k}"] for s in r["states"]] for r in rows]
            available = [v for v in ranges if all(pair[0] is not None for pair in v)]
            share = len(available) / len(rows)
            spread = average([hi / lo for v in available for lo, hi in v])
            grid.append(
                dict(
                    frames=frames,
                    k=k,
                    panels=len(rows),
                    available=len(available),
                    share=share,
                    mean_fold=spread,
                )
            )
            # Tie-break with smaller k. Selection uses no oracle, only width and availability.
            cost = spread if spread is not None else math.inf
            scores.append((-min(share, cfg["joint_release_target"]), cost, k))
        chosen[str(frames)] = min(scores)[2]
    return chosen, grid


def get_pair(s, method, k):
    return (s["low"], s["high"]) if method == "v1" else s[f"k{k}"]


def errors(estimates, truth):
    values = [e - truth for e in estimates if e is not None]
    return average(values), average([abs(e) for e in values])


def summarize(group, rows, oracle, k, bootstrap, rng):
    by_state = []
    masks = {}
    for method in ("v1", "fixed"):
        pairs = [[get_pair(s, method, k) for s in r["states"]] for r in rows]
        known = [all(a is not None for a, _ in v) for v in pairs]
        joint = [
            all(covers(pair, t["confirmed"]) for pair, t in zip(v, oracle, strict=True))
            for v in pairs
        ]
        masks[method] = (known, joint)
        for i, truth in enumerate(oracle):
            obs = [r["states"][i] for r in rows]
            intervals = [p[i] for p in pairs]
            widths = [width(p) for p in intervals]
            hits = [covers(p, truth["confirmed"]) for p in intervals]
            full_hits = [covers(p, truth["full"]) for p in intervals]
            ratio_hits = [
                covers((s["ratio_low"], s["ratio_high"]), truth["confirmed"] / truth["relax"])
                for s in obs
            ]
            km = [s["km"] for s in obs]
            naive = [s["naive"] for s in obs]
            km_err, km_abs = errors(km, truth["confirmed"])
            naive_err, naive_abs = errors(naive, truth["confirmed"])
            lo, hi = interval_count(hits)
            available = len(rows) - widths.count(None)
            by_state.append(
                dict(
                    group=group,
                    state=i,
                    method=method,
                    n=len(rows),
                    **truth,
                    available=available,
                    unknown=len(rows) - available,
                    hit=sum(hits),
                    all_hit_low=lo,
                    all_hit_high=hi,
                    hit_given_available=round(sum(hits) / available, 6) if available else None,
                    hit_full=sum(full_hits),
                    mean_width=average(widths),
                    km_unknown=km.count(None),
                    km_bias=km_err,
                    km_mae=km_abs,
                    km_bias_vs_full=errors(km, truth["full"])[0],
                    complete_unknown=naive.count(None),
                    complete_bias=naive_err,
                    complete_mae=naive_abs,
                    right_only=sum(s["right_only"] for s in obs),
                    completed=sum(s["completed"] for s in obs),
                    v1_ratio_known=sum(s["ratio_low"] is not None for s in obs),
                    v1_ratio_hit=sum(ratio_hits),
                )
            )
    a, b = masks["v1"]
    c, d = masks["fixed"]
    # Resample panels jointly, keeping both states and both methods together.
    diff = np.array(d, dtype=float) - np.array(b)
    boot = diff[rng.integers(0, len(rows), (bootstrap, len(rows)))].mean(axis=1)
    lo, hi = np.quantile(boot, [0.025, 0.975])
    summary = dict(
        group=group,
        n=len(rows),
        replicas=rows[0]["replicas"],
        frames=rows[0]["frames"],
        slots=k,
        primary_pass=sum(r["passed"] for r in rows),
        v1_known=sum(a),
        v1_hit=sum(b),
        fixed_known=sum(c),
        fixed_hit=sum(d),
        fixed_misses=sum(c) - sum(d),
        joint_low=interval_count(d)[0],
        joint_high=interval_count(d)[1],
        delta=round(diff.mean(), 6),
        delta_low=round(lo, 6),
        delta_high=round(hi, 6),
    )
    return summary, by_state
