"""Same training-seed and launch-seed draw across all test domains. No new predictions."""

import sys
from itertools import product
from pathlib import Path

import numpy as np

from ...v1 import panel
from .score import METRICS, SEEDS


def crossed(n):
    # Enumerate all draws with replacement within each crossed factor.
    def counts(k):
        draws = np.indices((k,) * k).reshape(k, -1).T
        return np.eye(k)[draws].mean(axis=1)

    return np.kron(counts(n), np.kron(counts(3), counts(2)))


def audit(out, dest):
    dest.mkdir()
    data = panel.read(out / "results/scores.csv")
    splits = panel.read(out / "input/split.csv")
    raw = {
        (r["domain"], r["condition"], r["label"], int(r["seed"]), int(r["reference"])): np.array(
            [float(r[k]) for k in METRICS]
        )
        for r in data
        if r["mode"] == "start"
    }
    jobs = panel.read(out / "fit/jobs.csv")
    groups = {
        axis: [r["domain"] for r in splits if r["axis"] == axis] for axis in ("family", "topology")
    }
    groups["all"] = [r["domain"] for r in splits]

    def fetch(d, t, arm, s, rep):
        if arm.endswith("-matched"):
            return sum(
                float(j["probability"]) * raw[d, t, j["label"], s, rep]
                for j in jobs
                if j["arm"] == arm.split("-")[0] and int(j["seed"]) == s
            )
        return raw[d, t, arm, s, rep]

    checks = []
    for g, ds in groups.items():
        weight = crossed(len(ds))
        for t, suffix in product(("320", "348"), ("", "-matched", "-cap")):
            b = np.array(
                [
                    fetch(d, t, "G2" + suffix, s, rep) - fetch(d, t, "G1" + suffix, s, rep)
                    for d, s, rep in product(ds, SEEDS, (1, 2))
                ]
            )
            lower, upper, bound = np.quantile(weight @ b, [0.025, 0.975, 0.9875], axis=0)
            for k, m in enumerate(METRICS):
                checks.append(
                    dict(
                        axis=g,
                        temperature_K=t,
                        candidate="G2" + suffix,
                        baseline="G1" + suffix,
                        metric=m,
                        delta=b[:, k].mean(),
                        lo95=lower[k],
                        hi95=upper[k],
                        simultaneous_upper95=bound[k],
                        draws=len(weight),
                        pass_all=int((bound <= 0).all() and (bound < 0).any()),
                    )
                )
    panel.table(dest / "crossed.csv", checks)
    long = panel.read(out / "results/long.csv")
    by = {
        (r["domain"], r["temperature_K"], r["label"], int(r["seed"]), int(r["replica"])): [
            float(r[m]) for m in METRICS
        ]
        for r in long
    }
    rng = np.random.default_rng(158)
    idx = rng.integers(5, size=(10000, 5))
    sid = rng.integers(3, size=(10000, 3))
    rows = []
    for d, t, label in product(groups["all"], ("320", "348", "379", "413", "450"), panel.ARMS):
        arr = np.array([[by[d, t, label, s, i] for i in range(5)] for s in SEEDS])
        low, high = np.quantile(
            arr[sid[:, :, None], idx[:, None, :]].mean((1, 2)), [0.025, 0.975], axis=0
        )
        for k, m in enumerate(METRICS):
            rows.append(
                dict(
                    domain=d,
                    temperature_K=t,
                    label=label,
                    metric=m,
                    mean=arr[:, :, k].mean(),
                    lo95=low[k],
                    hi95=high[k],
                )
            )
    panel.table(dest / "long_domains.csv", rows)


if __name__ == "__main__":
    audit(*map(Path, sys.argv[1:]))
