"""Post-run sensitivity and accounting tables, using only sealed D1 outputs."""

import argparse
import json
from pathlib import Path
from time import perf_counter, process_time

import numpy as np

from .panel import ARMS, SEEDS, check, dump, read, sha, table
from .score import METRICS


def shared_seeds(out, scores, folds):
    """Keep the same seed multiplicities across all domains in a bootstrap draw."""
    groups = [part["test"] for part in folds.values()]
    order = [d for group in groups for d in group]
    rng = np.random.default_rng(90210)
    n = 10000
    sampled = rng.integers(len(groups), size=(n, len(groups)))
    seeds = rng.integers(len(SEEDS), size=(n, len(SEEDS)))
    weights = np.zeros((n, len(order), len(SEEDS), 2))
    for k, group in enumerate(groups):
        ids = [order.index(d) for d in group]
        row = np.repeat(np.where(sampled == k)[0], len(group))
        domains = rng.choice(ids, len(row))
        refs = rng.integers(2, size=(len(row), 2))
        np.add.at(
            weights,
            (row[:, None, None], domains[:, None, None], seeds[row, :, None], refs[:, None, :]),
            1 / (len(groups) * len(ids) * len(SEEDS) * 2),
        )
    weights = weights.reshape(n, -1)
    np.testing.assert_allclose(weights.sum(1), 1)
    values = {}
    for r in scores:
        label = r["label"]
        name = label.split("-budget")[0]
        if name not in ARMS:
            continue
        key = r["domain"], int(r["seed"])
        block = np.array([[float(r[f"ref{i}_{m}"]) for m in METRICS] for i in [1, 2]])
        values[label, *key] = block
        if p := float(r["budget_prob"]):
            matched = (name + "-matched", *key)
            values[matched] = values.get(matched, 0) + p * block
    rows = []
    for a, b in [("G1", "G0"), ("G2", "G1"), ("G2-matched", "G1-matched")]:
        delta = np.array([values[a, d, s] - values[b, d, s] for d in order for s in SEEDS])
        estimates = weights @ delta.reshape(-1, 4)
        for k, m in enumerate(METRICS):
            lo, hi, upper = np.quantile(estimates[:, k], [0.025, 0.975, 0.9875])
            rows.append(dict(candidate=a, baseline=b, metric=m, lo95=lo, hi95=hi, upper95=upper))
    table(out / "shared_seeds.csv", rows)


def audit(run, out):
    t, c = perf_counter(), process_time()
    meta = json.loads((run / "receipt.json").read_text())
    check(run, {"freeze.json": meta["freeze_sha256"]})
    check(run, json.loads((run / "freeze.json").read_text())["files"])
    check(run / "results", meta["scores"])
    out.mkdir(parents=True, exist_ok=False)
    folds = json.loads((run / "split.json").read_text())
    acquisition = read(run / "acquisition.csv")
    costs = {(r["domain"], r["op"]): float(r["wall_s"]) for r in acquisition}
    batch = []
    for key in [*sorted({d for d, _ in costs}), "all_once"]:
        names = sorted({d for d, _ in costs}) if key == "all_once" else [key]
        prep, ref, first, p2, f2, matched = np.sum(
            [
                [
                    costs[d, "prep"],
                    costs[d, "ref1"] + costs[d, "ref2"],
                    costs[d, "plain"],
                    costs[d, "plain_b"],
                    costs[d, "fixed_b"],
                    min(costs[d, "plain_b"], costs[d, "fixed_b"]),
                ]
                for d in names
            ],
            axis=0,
        )
        batch.append(
            dict(
                domain=key,
                prep_s=prep,
                references_s=ref,
                first_s=first,
                plain_b_s=p2,
                fixed_b_s=f2,
                G1_cold_s=prep + first + p2,
                G2_cold_s=prep + first + f2,
                matched_cold_s=prep + first + matched,
                total_distinct_s=prep + ref + first + p2 + f2,
            )
        )
    table(out / "batch.csv", batch)
    jobs = read(run / "jobs.csv")
    budgets = []
    for f, part in folds.items():
        expected = sum(
            costs[d, "plain"] + min(costs[d, "plain_b"], costs[d, "fixed_b"]) for d in part["train"]
        )
        for arm in ARMS[1:]:
            for seed in SEEDS:
                x = [
                    r
                    for r in jobs
                    if r["fold"] == f
                    and r["arm"] == arm
                    and int(r["seed"]) == seed
                    and float(r["budget_prob"]) > 0
                ]
                p = np.array([float(r["budget_prob"]) for r in x])
                v = np.array([float(r["acquisition_s"]) for r in x])
                np.testing.assert_allclose([p.sum(), p @ v], [1, expected], atol=1e-12, rtol=0)
                budgets.append(
                    dict(
                        fold=f,
                        arm=arm,
                        seed=seed,
                        min_s=v.min(),
                        max_s=v.max(),
                        expected_s=p @ v,
                        prob_over=p[v > expected + 1e-12].sum(),
                    )
                )
    table(out / "budgets.csv", budgets)
    scores = read(run / "results/scores.csv")
    probs = {(r["fold"], r["label"], r["seed"]): r["budget_prob"] for r in jobs}
    for r in scores:
        r["budget_prob"] = probs[r["fold"], r["label"], r["seed"]]
    shared_seeds(out, scores, folds)
    by_temp = []
    external = read(run / "results/conditions.csv")
    means = {r["label"]: float(r["acquisition_s"]) for r in read(run / "results/ablation.csv")}
    for temp in sorted({r["temperature_K"] for r in external}):
        for label in ARMS:
            values = [r for r in external if r["temperature_K"] == temp and r["label"] == label]

            def avg(k, data=values):
                return np.mean(
                    [np.mean([float(r[k]) for r in data if r["fold"] == f]) for f in folds]
                )

            e1, e2 = avg("native_mae"), avg("near_new_mae")
            if label == "G0":
                baseline = (e1, e2)
            by_temp.append(
                dict(
                    temperature_K=temp,
                    label=label,
                    native=e1,
                    near_new=e2,
                    response_mae=avg("mean_abs_response_error"),
                    native_gain_per_s=(baseline[0] - e1) / means[label] if means[label] else "",
                    near_gain_per_s=(baseline[1] - e2) / means[label] if means[label] else "",
                )
            )
    table(out / "temperatures.csv", by_temp)
    dump(
        out / "manifest.json",
        dict(
            source=sha(run / "receipt.json"),
            program=sha(Path(__file__)),
            files={p.name: sha(p) for p in sorted(out.glob("*.csv"))},
            wall_s=perf_counter() - t,
            cpu_s=process_time() - c,
        ),
    )


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("run", type=Path)
    ap.add_argument("out", type=Path)
    opt = ap.parse_args()
    audit(opt.run, opt.out)
