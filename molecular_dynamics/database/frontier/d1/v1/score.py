"""Only score sealed C-alpha coordinates. Never load a learned model or tune on a reference."""

import json

import numpy as np

from ...internal import assess
from .panel import ARCHIVE, ARMS, OBS, SEEDS, check, read, table

METRICS = assess.PRIMARY
KEYS = (
    *METRICS,
    "valid_fraction",
    "recall",
    "false_positive",
    "worst_site_nm",
    "pass_all",
    "interval_coverage",
    "interval_width_nm",
    "acquisition_s",
)


def measure(a, x, refs):
    if x.shape != (32, len(a), 3) or not np.isfinite(x).all():
        raise ValueError("missing or malformed predictions")
    i, j, d, masks, geom, obs = assess._setup(a, x, refs)
    g = assess._observables(geom, np.full(len(x), 1 / len(x)))
    by_ref = [assess._compare(g, o, masks) for o in obs]
    between = assess._compare(obs[0], obs[1], masks)
    ref = np.array([[v[k] for k in METRICS] for v in by_ref])
    floor = np.array([between[k] for k in METRICS])
    bonds = np.linalg.norm(np.diff(x, axis=1), axis=2)
    u, v = np.triu_indices(len(a), 2)
    valid = (
        (bonds.min(1) >= 0.27)
        & (bonds.max(1) <= 0.46)
        & (np.linalg.norm(x[:, u] - x[:, v], axis=-1).min(1) > 0.25)
    )
    changes = np.abs(np.stack([o["occ"] for o in obs]) - (d < 0.8))
    pos = (changes >= 0.1 - 1e-12).all(0)
    neg = (changes < 1e-12).all(0)
    hit = np.abs(g["occ"] - (d < 0.8)) >= 0.1
    if not pos.any() or not neg.any():
        raise ValueError("undefined diagnostic ratio")
    lower, upper = np.quantile(np.linalg.norm(x[:, i] - x[:, j], axis=-1), [0.05, 0.95], axis=0)
    dist = np.linalg.norm(refs[:, :, i] - refs[:, :, j], axis=-1)
    extra = dict(
        valid_fraction=valid.mean(),
        recall=hit[pos].mean(),
        false_positive=hit[neg].mean(),
        worst_site_nm=max(o["rmsf_max_nm"] for o in by_ref),
        pass_all=int(np.all(ref.mean(0) <= floor + 1e-12)),
        interval_coverage=((dist >= lower) & (dist <= upper)).mean(),
        interval_width_nm=(upper - lower).mean(),
    )
    return ref, floor, extra, (pos.sum(), neg.sum(), (hit & pos).sum(), (hit & neg).sum())


def conditions(d, x, observations):
    i, j = observations[d + "_ij"].astype(int) - 1
    r = observations[d + "_r"] / 10
    pred = (np.linalg.norm(x[:, i] - x[:, j], axis=2) < 0.8).mean(0)
    bits = np.unpackbits(observations[d + "_bits"], axis=-1, count=len(i))
    empirical = bits.mean(axis=2)
    for temp, occ in zip((320, 348, 379, 413, 450), empirical, strict=True):
        err = abs(occ - pred)
        yield dict(
            temperature_K=temp,
            native_mae=err[:, r < 0.8].mean(),
            near_new_mae=err[:, (r >= 0.8) & (r < 0.95)].mean(),
            mean_abs_response_error=abs(occ.mean(0) - empirical[0].mean(0))[r < 0.95].mean(),
            predicted_temperature_response=0,
        )


def collect(out, dest):
    frozen = json.loads((out / "freeze.json").read_text())
    check(out, frozen["files"])
    logs, ood, blended = [], [], {}
    folds = json.loads((out / "split.json").read_text())
    with np.load(out / "predictions.npz") as coords, np.load(ARCHIVE) as z, np.load(OBS) as obs:
        expected = set()
        for job in read(out / "jobs.csv"):
            fold, label, seed = job["fold"], job["label"], int(job["seed"])
            part = folds[fold]
            if (
                job["train"].split("|") != part["train"]
                or job["test"].split("|") != part["test"]
                or set(part["train"]) & set(part["test"])
            ):
                raise ValueError("wrong fold")
            for d in part["test"]:
                key = f"{d}__{label}__{seed}"
                if key in expected:
                    raise ValueError("duplicate prediction")
                expected.add(key)
                x = coords[key].astype(float)
                ref, floor, extra, counts = measure(z[d + "_initial"], x, z[d + "_refs"])
                extra["acquisition_s"] = float(job["acquisition_s"])
                block = np.column_stack([ref, np.tile(list(extra.values()), (2, 1))])
                name = dict(fold=fold, domain=d, label=label, seed=seed)
                logs.append(
                    dict(
                        **name,
                        **dict(zip(KEYS, block.mean(0), strict=True)),
                        **{"reference_" + k: v for k, v in zip(METRICS, floor, strict=True)},
                        **{
                            f"ref{n + 1}_" + k: ref[n, m]
                            for n in range(2)
                            for m, k in enumerate(METRICS)
                        },
                        positives=counts[0],
                        negatives=counts[1],
                        true_hits=counts[2],
                        false_hits=counts[3],
                    )
                )
                if "-budget" not in label:
                    blended[label, d, seed] = block
                if prob := float(job["budget_prob"]):
                    budget = job["arm"] + "-matched", d, seed
                    blended[budget] = blended.get(budget, 0) + prob * block
                if label in ARMS:
                    ood.extend(dict(**name, **r) for r in conditions(d, x, obs))
        if set(coords.files) != expected:
            raise ValueError("unexpected prediction keys")
    table(dest / "scores.csv", logs)
    table(dest / "conditions.csv", ood)
    return blended, folds


def draws(folds):
    """Paired bootstrap: group, then whole domain, then independent reference and paired seed."""
    rng = np.random.default_rng(90210)
    n = 10000
    fold_ids = rng.integers(len(folds), size=(n, len(folds)))
    order = [d for part in folds.values() for d in part["test"]]
    weights = np.zeros((n, len(order), len(SEEDS), 2))
    for k, part in enumerate(folds.values()):
        ids = [order.index(d) for d in part["test"]]
        row, _ = np.where(fold_ids == k)
        row = np.repeat(row, len(ids))
        domain = rng.choice(ids, len(row))
        seeds = rng.integers(len(SEEDS), size=(len(row), len(SEEDS)))
        refs = rng.integers(2, size=(len(row), 2))
        np.add.at(
            weights,
            (row[:, None, None], domain[:, None, None], seeds[:, :, None], refs[:, None, :]),
            1 / (len(folds) * len(ids) * len(SEEDS) * 2),
        )
    return weights.reshape(n, -1)


def aggregate(blended, folds, dest):
    order = [d for part in folds.values() for d in part["test"]]
    groups = [part["test"] for part in folds.values()]
    labels = sorted({k[0] for k in blended})
    boot = draws(folds)
    means, resampled, by_domain, by_seed = {}, {}, [], []
    for label in labels:
        x = np.array([[blended[label, d, s] for s in SEEDS] for d in order])
        group_means = np.array([x[[order.index(d) for d in g]].mean(0) for g in groups])
        means[label] = group_means.mean((0, 1, 2))
        resampled[label] = boot @ x.reshape(-1, len(KEYS))
        for k, s in enumerate(SEEDS):
            by_seed.append(
                dict(
                    label=label,
                    seed=s,
                    **dict(zip(KEYS, group_means[:, k].mean((0, 1)), strict=True)),
                )
            )
        for d, values in zip(order, x, strict=True):
            for k, m in enumerate(METRICS):
                v = values[:, :, k]
                # Exact distribution for a domain: resample 3 seeds and 2 intact references.
                ss = np.indices((3, 3, 3)).reshape(3, -1).T
                rr = np.indices((2, 2)).reshape(2, -1).T
                means_d = v[ss[:, None, :, None], rr[None, :, None, :]].mean((2, 3))
                lo, hi = np.quantile(means_d, [0.025, 0.975])
                by_domain.append(
                    dict(label=label, domain=d, metric=m, mean=v.mean(), lo95=lo, hi95=hi)
                )
    table(dest / "domains.csv", by_domain)
    table(dest / "seeds.csv", by_seed)
    table(
        dest / "ablation.csv",
        [dict(label=label, **dict(zip(KEYS, means[label], strict=True))) for label in labels],
    )
    curve = []
    for label in [
        "G0",
        "G1-first",
        "G1",
        "G2",
        "G5-raw",
        "G1-matched",
        "G2-matched",
        "G5-raw-matched",
    ]:
        v = means[label]
        for k, m in enumerate(METRICS):
            curve.append(
                dict(
                    label=label,
                    metric=m,
                    acquisition_s=v[-1],
                    error=v[k],
                    gain_per_s=(means["G0"][k] - v[k]) / v[-1] if v[-1] else "",
                )
            )
    table(dest / "learning_curve.csv", curve)
    comparisons = []
    for candidate, baseline in [
        ("G1", "G0"),
        ("G2", "G1"),
        ("G2-matched", "G1-matched"),
        ("G2", "G5-raw"),
        ("G2-matched", "G5-raw-matched"),
        ("G1-ESM", "G1"),
        ("G1-flow", "G0-flow"),
        ("G2-flow", "G1-flow"),
        ("G1", "NN"),
    ]:
        delta = means[candidate] - means[baseline]
        diff = resampled[candidate] - resampled[baseline]
        upper = np.quantile(diff[:, :4], 1 - 0.05 / 4, axis=0)
        passed = (upper <= 0).all() and (upper < 0).any() and delta[4] >= 0
        for i, m in enumerate(METRICS):
            lo, hi = np.quantile(diff[:, i], [0.025, 0.975])
            comparisons.append(
                dict(
                    candidate=candidate,
                    baseline=baseline,
                    metric=m,
                    delta=delta[i],
                    lo95=lo,
                    hi95=hi,
                    simultaneous_upper95=upper[i],
                    valid_fraction_delta=delta[4],
                    joint_pass=int(passed),
                )
            )
    table(dest / "paired.csv", comparisons)


def evaluate(out, dest):
    dest.mkdir(parents=True, exist_ok=False)
    blended, folds = collect(out, dest)
    aggregate(blended, folds, dest)
