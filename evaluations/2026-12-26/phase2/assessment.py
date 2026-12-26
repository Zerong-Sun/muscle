"""Evaluate already locked anonymous records. No model, candidate generation or data loading."""

import math
from collections import Counter, defaultdict
from statistics import mean, stdev

import numpy as np
from planning import P, sample_size
from scipy.stats import t


def require(ok, msg):
    if not ok:
        raise ValueError(msg)


def number(x):
    return type(x) in (int, float) and math.isfinite(x)


def requirements(repeat_p95, cost, value, pilot_sd):
    require(all(number(x) for x in [repeat_p95, cost, value, pilot_sd]), "unverified inputs")
    require(repeat_p95 >= 0 and value > 0 and pilot_sd > 0, "invalid inputs")
    return (
        max(P["delta_research_pp"], repeat_p95, max(0, cost) / value),
        max(P["research_group_count"], sample_size(pilot_sd)),
    )


def contrast(values, delta, n):
    require(
        number(delta)
        and delta >= P["delta_research_pp"]
        and type(n) is int
        and n >= P["research_group_count"],
        "unlocked limits",
    )
    require(len(values) == n and all(number(x) for x in values), "incomplete group ledger")
    avg = mean(values)
    half = float(t.ppf(1 - P["alpha_two_sided"] / 2, n - 1)) * stdev(values) / math.sqrt(n)
    worst = (sum(values) - max(values)) / (n - 1)
    return dict(
        mean_pp=avg,
        ci95_pp=[avg - half, avg + half],
        min_loo_pp=worst,
        clears=bool(avg - half > delta and worst > P["loo_min_exclusive_pp"]),
    )


def assess(tasks, results, delta, n):
    """Join locked results by task, opaque ID and level."""
    arms = P["arms"]
    pairs = P["ordered_tests"] + P["exploratory"]
    require(len({a["task"] for a in tasks}) == len(tasks), "duplicate task")
    require(len({a["block"] for a in tasks}) == n, "missing block")
    require(all(a["block"] and a["task"] for a in tasks), "missing identifier")
    require(not {a["block"] for a in tasks} & P["candidate_decisions"].keys(), "sealed source")
    require(type(n) is int and n >= P["research_group_count"], "ineligible sample size")
    totals = Counter()
    by_axis = {}
    records = []
    values = defaultdict(dict)
    required_keys = set()
    item_block = {}
    for task in tasks:
        key = task["task"]
        levels = task["levels"]
        require(all(isinstance(v, list) for v in levels.values()), "invalid levels")
        require(set(levels) == set(P["axes"]) and set(task["arms"]) == set(arms), "unmatched trial")
        for axis in P["axes"]:
            require(
                len(levels[axis]) == len(set(levels[axis])) >= P["levels_per_axis_min"],
                "need distinct levels",
            )
        seen = set()
        for arm in arms:
            a = task["arms"][arm]
            require(
                number(a["cost"]) and 0 <= a["cost"] <= P["compute_original_batch_units_cap"],
                "budget",
            )
            require(
                isinstance(a["outputs"], list)
                and len(a["outputs"]) == P["output_slots_per_arm_task"]
                and all(isinstance(x, str) and x.strip() for x in a["outputs"]),
                "slots",
            )
            require(a["pick"] in a["outputs"], "unregistered selection")
            for item in a["outputs"]:
                require(
                    item_block.setdefault(item, task["block"]) == task["block"],
                    "item crosses blocks",
                )
            seen.add(a["pick"])
            totals[arm + "_duplicate_slots"] += len(a["outputs"]) - len(set(a["outputs"]))
        for item in sorted(seen):
            scores = []
            by_axis[key, item] = {}
            for axis, weight in zip(P["axes"], P["axis_weights"], strict=True):
                ys = []
                for level in levels[axis]:
                    required_keys.add((key, item, axis, level))
                    y = results.get((key, item, axis, level))
                    totals["required"] += 1
                    if y is None:
                        totals["missing"] += 1
                    else:
                        require(number(y) and y >= 0, "invalid outcome")
                        ys.append(y)
                if len(ys) == len(levels[axis]):
                    by_axis[key, item][axis] = mean(ys)
                    scores.append(weight * mean(ys))
            if len(scores) == len(P["axes"]):
                values[key][item] = sum(scores)
        for left, right in pairs:
            x, y = (task["arms"][arm] for arm in (left, right))
            a, b = x["pick"], y["pick"]
            available = a in values[key] and b in values[key]
            diff = values[key][a] - values[key][b] if available else None
            records.append(
                dict(
                    block=task["block"],
                    task=key,
                    comparison=left + "-" + right,
                    changed_slots=sum(
                        i != j for i, j in zip(x["outputs"], y["outputs"], strict=True)
                    ),
                    changed_set=set(x["outputs"]) != set(y["outputs"]),
                    changed_pick=a != b,
                    difference_pp=diff,
                    by_axis_pp={
                        axis: by_axis[key, a][axis] - by_axis[key, b][axis]
                        if axis in by_axis[key, a] and axis in by_axis[key, b]
                        else None
                        for axis in P["axes"]
                    },
                    loss=(diff < 0) if available else None,
                )
            )
    require(results.keys() <= required_keys, "unexpected measurements")
    coverage = 1 - totals["missing"] / totals["required"]
    report = dict(coverage=coverage, counts=dict(totals), tasks=records, contrasts={})
    report["response"] = {}
    for left, right in pairs:
        name = left + "-" + right
        part = [r for r in records if r["comparison"] == name]
        report["response"][name] = dict(
            slot_change_rate=mean(x["changed_slots"] for x in part)
            / P["output_slots_per_arm_task"],
            set_change_rate=mean(x["changed_set"] for x in part),
            pick_change_rate=mean(x["changed_pick"] for x in part),
            worse_tasks=sum(x["loss"] is True for x in part),
            missing_tasks=sum(x["loss"] is None for x in part),
        )
    report["duplicate_rates"] = {
        a: totals[a + "_duplicate_slots"] / (len(tasks) * P["output_slots_per_arm_task"])
        for a in arms
    }
    if coverage < P["coverage_required"]:
        return report
    for i, (left, right) in enumerate(pairs):
        name = left + "-" + right
        grouped = defaultdict(list)
        for r in records:
            if r["comparison"] == name:
                grouped[r["block"]].append(r["difference_pp"])
        diffs = {k: mean(v) for k, v in grouped.items()}
        stat = contrast(list(diffs.values()), delta, n)
        stat["groups_pp"] = diffs
        stat["by_axis_pp"] = {
            axis: mean(
                mean(
                    r["by_axis_pp"][axis]
                    for r in records
                    if r["comparison"] == name and r["block"] == group
                )
                for group in grouped
            )
            for axis in P["axes"]
        }
        stat["passes_hierarchy"] = stat.pop("clears") and (
            i == 0 or (i == 1 and report["contrasts"]["dynamic-original"]["passes_hierarchy"])
        )
        report["contrasts"][name] = stat
    return report


def score_diagnostics(measured, predicted, reference):
    """One pair, one axis. The ledger supplies aligned levels and a frozen comparator."""
    require(len(measured) == len(predicted) == len(reference) >= 2, "incomplete axis")
    require(all(number(v) for v in [*measured, *reference]), "invalid gaps")
    require(all(v is None or number(v) for v in predicted), "invalid predictions")
    pred = [b if p is None else p for p, b in zip(predicted, reference, strict=True)]
    y = np.array(measured)

    def errors(v):
        gaps = np.array(v) - y
        return float(np.mean(np.abs(gaps[1:] - gaps[0])))

    def regret(v):
        return mean(
            abs(a) * (0.5 if b == 0 else int(a * b < 0)) for a, b in zip(measured, v, strict=True)
        )

    return dict(
        delta_mae_improvement_pp=errors([0] * len(y)) - errors(pred),
        loss_saved_pp=regret(reference) - regret(pred),
        answered=sum(v is not None for v in predicted) / len(predicted),
        missed_reversal=min(measured) < 0 < max(measured) and not min(pred) < 0 < max(pred),
    )
