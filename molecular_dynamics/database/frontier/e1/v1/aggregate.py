"""Pair elapsed process costs by domain or seed block. Never resample individual frames."""

from collections import defaultdict
from itertools import product

import numpy as np


def interval(a, b):
    a, b = np.asarray(a), np.asarray(b)
    assert a.shape == b.shape and a.ndim == 1 and 2 <= len(a) <= 6
    # Enumerate all n**n ordered bootstrap samples. These are descriptive small-panel limits.
    ids = np.asarray(list(product(range(len(a)), repeat=len(a))))
    samples = 100 * (1 - b[ids].sum(1) / a[ids].sum(1))
    return dict(
        control_s=a.sum(),
        candidate_s=b.sum(),
        saving_pct=100 * (1 - b.sum() / a.sum()),
        low95_pct=np.percentile(samples, 2.5),
        high95_pct=np.percentile(samples, 97.5),
    )


def aggregate(tables):
    stages = {r["stage"] for r in tables["pairs"]}
    for name in ["S01", "S03", "S06", "S04+S07"]:
        ids = name.split("+")
        if not set(ids) <= stages:
            continue
        explicit = len(ids) > 1
        for arm in ["stock", "v16", "loop"] if explicit else ["stock"]:
            data = [r for r in tables["pairs"] if r["stage"] in ids and r["engine"] == arm]
            costs = defaultdict(lambda: np.zeros(2))
            for r in data:
                key = r["block"] if explicit else r["domain"]
                costs[key] += np.array([r["cold_per_job_s"], r["batch_per_job_s"]]) * 2
            if explicit:
                assert len(data) == 6 and sum(r["first"] == "cold" for r in data) == 3
            else:
                assert len(costs) == 5
            matched = sum(r["matched"] for r in data)
            passed = sum(r["pass_all"] for r in data)
            score = interval(*np.array(list(costs.values())).T)
            tables["comparisons"].append(
                dict(
                    stage=name,
                    engine=arm,
                    unit="block" if explicit else "domain",
                    units=len(costs),
                    pairs=len(data),
                    matched=matched,
                    replicas=len(data) * 2,
                    qualified_batches=passed,
                    faster=sum(r["saving_pct"] > 0 for r in data),
                    paired_median_pct=np.median([r["saving_pct"] for r in data]),
                    **score,
                    control_s_per_matched_qualified_batch=score["control_s"] / passed
                    if passed and matched == len(data) * 2
                    else None,
                    candidate_s_per_matched_qualified_batch=score["candidate_s"] / passed
                    if passed and matched == len(data) * 2
                    else None,
                )
            )
    if {"S04", "S07"} <= stages:
        for key in ["cold_pair_s", "batch_s"]:
            paired = defaultdict(dict)
            for row in tables["pairs"]:
                if row["stage"] in ("S04", "S07"):
                    paired[row["block"]][row["engine"]] = row[key]
            for arm in ("stock", "loop"):
                a = np.array([v["v16"] for v in paired.values()])
                b = np.array([v[arm] for v in paired.values()])
                tables["engines"].append(
                    dict(
                        mode=key,
                        control="v16",
                        candidate=arm,
                        faster=int(sum(a > b)),
                        pairs=len(a),
                        median_pct=np.median(100 * (1 - b / a)),
                        **interval(a, b),
                    )
                )
