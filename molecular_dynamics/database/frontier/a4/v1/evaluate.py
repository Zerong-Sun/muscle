"""Reference-only scoring. The second velocity is opened after the review list freezes."""

from itertools import product

import numpy as np

from .models import ARMS, FRAMES, SEEDS, contacts, probabilities, rmsf


def key(row):
    return (row["domain"], row["temperature_K"], row["method"])


def error(p, q):
    return float(np.abs(p - q).mean())


def evaluate(index, predictions, starts, archive, second):
    """Apply the fixed seed schedule. No fitting or resampling of predictions."""
    meta = {r["domain"]: r for r in index}
    data, measured = [], {}
    for pred in predictions:
        name, temp, arm = key(pred)
        external = meta[name]["role"] == "test"
        if not external and second:
            continue
        if (name, temp) not in measured:
            i = 2 if not external or second else 1
            z = archive[f"{name}_{temp}_{i}"].astype(float)
            x = starts[name]
            if z.shape != (50, len(x), 3) or not np.isfinite(z).all():
                raise ValueError("invalid reference frames")
            measured[name, temp] = (probabilities(contacts(x), z), rmsf(x, z))
        q, r = measured[name, temp]
        p = np.asarray(pred["prob"])
        if p.shape != q.shape or len(p) != pred["pairs"] or not np.all((p >= 0) & (p <= 1)):
            raise ValueError("invalid contact predictions")
        # Estimate observed frequency of the predicted majority class.
        accuracy = np.where(p >= 0.5, q, 1 - q).mean()
        data.append(
            dict(
                **{k: v for k, v in pred.items() if k not in ("prob", "rmsf_nm", "valid_by_seed")},
                axis=meta[name]["axis"],
                component=meta[name]["component"],
                tm_max=meta[name]["tm_max"],
                velocity=(31902 if second else 31901) if external else 21902,
                contact_mae=error(p, q),
                rmsf_mae_nm=error(np.asarray(pred["rmsf_nm"]), r),
                observed_majority=accuracy,
                confidence_gap=pred["confidence"] - accuracy,
            )
        )
    return data, measured


def alarm(far, near):
    return (
        far["tm_max"] < near["tm_max"]
        and far["contact_mae"] > near["contact_mae"]
        and far["confidence"] > near["confidence"]
    )


def shortlist(first):
    records = []
    for far in first:
        if far["axis"] == "velocity":
            continue
        for near in first:
            if key(near)[1:] != key(far)[1:] or near["tm_max"] <= far["tm_max"]:
                continue
            records.append(
                dict(
                    far=far["domain"],
                    near=near["domain"],
                    temperature_K=far["temperature_K"],
                    method=far["method"],
                    near_axis=near["axis"],
                    similarity_drop=near["tm_max"] - far["tm_max"],
                    error_increase=far["contact_mae"] - near["contact_mae"],
                    confidence_increase=far["confidence"] - near["confidence"],
                    triggered=bool(alarm(far, near)),
                )
            )
    return records


def confirm(pairs, first, second):
    new = {key(r): r for r in first + second}
    result = []
    for p in pairs:
        k = (p["temperature_K"], p["method"])
        far = new[(p["far"], *k)]
        near = new[(p["near"], *k)]
        result.append(
            dict(
                **p,
                review_far_seed=far["velocity"],
                review_near_seed=near["velocity"],
                review_error_increase=far["contact_mae"] - near["contact_mae"],
                reproduced=p["triggered"] and bool(alarm(far, near)),
            )
        )
    return result


def combine(first, second):
    other = {key(r): r for r in second}
    means = []
    for r in first:
        s = other.get(key(r), r)
        item = {k: v for k, v in r.items() if k != "velocity"}
        for k in ("contact_mae", "rmsf_mae_nm", "observed_majority", "confidence_gap"):
            item[k] = (s[k] + r[k]) / 2
        means.append(dict(**item, reference_count=1 if r["axis"] == "velocity" else 2))
    return means


def interval(items, field):
    """Resample whole training-linked groups; each draw retains all family members."""
    groups = {}
    for r in items:
        groups.setdefault(r["component"], []).append(r[field])
    n = len(groups)
    draws = [np.mean([v for g in trial for v in groups[g]]) for trial in product(groups, repeat=n)]
    return np.quantile(draws, [0.025, 0.975])


def summary(items):
    accepted = [r for r in items if not r["refusal"]]
    errors = [r["contact_mae"] for r in accepted]
    lo, hi = interval(items, "contact_mae")
    n = len(items)
    return dict(
        n=n,
        components=len({r["component"] for r in items}),
        accepted=len(accepted),
        refusal_rate=1 - len(accepted) / n,
        coverage=len(accepted) / n,
        valid_fraction=np.mean([r["valid_frames"] / (FRAMES * len(SEEDS)) for r in items]),
        contact_mae=np.mean([r["contact_mae"] for r in items]),
        lo95=lo,
        hi95=hi,
        accepted_contact_mae=np.mean(errors) if accepted else None,
        penalized_risk=(sum(errors) + n - len(accepted)) / n,
        rmsf_mae_nm=np.mean([r["rmsf_mae_nm"] for r in items]),
        confidence=np.mean([r["confidence"] for r in items]),
        confidence_gap=np.mean([r["confidence_gap"] for r in items]),
    )


def strata(means):
    result = []
    for axis in ("velocity", "family", "topology", "post_cutoff", "temperature"):
        for arm in ARMS:
            temp = 348 if axis == "temperature" else 320
            sub = [
                r
                for r in means
                if r["method"] == arm
                and r["temperature_K"] == temp
                and (
                    r["axis"] != "velocity"
                    if axis in ("post_cutoff", "temperature")
                    else r["axis"] == axis
                )
            ]
            result.append(
                dict(
                    axis=axis,
                    temperature_K=temp,
                    method=arm,
                    exposure="unknown" if arm == "esm" else "no_pretraining",
                    **summary(sub),
                )
            )
    return result


def temperature_shift(pred, first, second):
    predicted = {key(p): np.array(p["prob"]) for p in pred}
    records = []
    for (d, temp, arm), high in predicted.items():
        if temp != 348:
            continue
        low = predicted[d, 320, arm]
        for seed, ref in [(31901, first), (31902, second)]:
            actual = ref[d, 348][0] - ref[d, 320][0]
            records.append(
                dict(
                    domain=d,
                    method=arm,
                    paired_seed=seed,
                    change_mae=error(high - low, actual),
                    repeat_320_mae=error(np.zeros_like(low), actual),
                    change_minus_repeat=error(high - low, actual) - np.abs(actual).mean(),
                )
            )
    return records


def comparisons(means):
    """Descriptive paired sensitivity to the structural retrieval baseline."""
    baseline = {(r["domain"], r["temperature_K"]): r for r in means if r["method"] == "nearest"}
    result = []
    for arm in ARMS[1:]:
        for axis in ("velocity", "family", "topology", "post_cutoff", "temperature"):
            temp = 348 if axis == "temperature" else 320
            sub = [
                r
                for r in means
                if r["method"] == arm
                and r["temperature_K"] == temp
                and (
                    r["axis"] != "velocity"
                    if axis in ("post_cutoff", "temperature")
                    else r["axis"] == axis
                )
            ]
            for field in ("contact_mae", "rmsf_mae_nm"):
                diffs = [
                    dict(
                        component=r["component"],
                        delta=r[field] - baseline[r["domain"], temp][field],
                    )
                    for r in sub
                ]
                lo, hi = interval(diffs, "delta")
                result.append(
                    dict(
                        axis=axis,
                        temperature_K=temp,
                        method=arm,
                        metric=field,
                        vs="nearest",
                        n=len(diffs),
                        mean_delta=np.mean([d["delta"] for d in diffs]),
                        lo95=lo,
                        hi95=hi,
                    )
                )
    return result
