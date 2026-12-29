"""Three shared-input heads. The offline predictor only requires NumPy and a frozen checkpoint."""

import argparse
import json
from pathlib import Path

import numpy as np

UPDATES = 160
SAMPLES = 96
SEEDS = (1021, 1031, 1033, 1039, 1049, 1051, 1061, 1063)
FEES = {
    "G0": 1,
    "G1": 2,
    "G2": 4,
    "G3-label": 6,
    "G3": 6,
    "G4": 18,
    "G4-no-entry": 18,
    "G5-time": 18,
    "G5-raw": 4,
}
MATCH = {"count": 144, "cost": 1296}


def masks(arm):
    if arm not in FEES:
        raise ValueError(arm)
    return dict(
        structure=True,
        population=FEES[arm] >= 6,
        experiment=FEES[arm] >= 6 and arm != "G3-label",
        time=FEES[arm] >= 18,
    )


def features(c):
    return np.array([1.0, c, c * c])


def softmax(a):
    e = np.exp(a - a.max(axis=-1, keepdims=True))
    return e / e.sum(axis=-1, keepdims=True)


def initial(seed):
    return np.random.default_rng([seed, 11]).normal(0, 0.025, (3, 21))


def fit(records, arm, seed):
    """Full-batch updates on fixed-size sufficient statistics. No evaluation labels in records."""
    active = masks(arm)
    x = np.stack([features(c) for c in records])
    y = np.stack([r["moments"] for r in records.values()])
    observed = np.isfinite(y)
    y = np.nan_to_num(y)
    w = initial(seed)
    geometry, logits, clock = w[:, :6], w[:, 6:9], w[:, 9:]
    if active["population"]:
        labels = np.stack([r["population"] for r in records.values()])
        if active["experiment"]:
            f = np.asarray(next(iter(records.values()))["observable"])
            measured = np.array([r["measurement"] for r in records.values()])
    if active["time"]:
        duration, exits, cw = np.stack([r["counts"] for r in records.values()], axis=1)
        if arm == "G4-no-entry":
            duration, exits, cw = (
                v.sum(-1, keepdims=True).repeat(2, axis=-1) for v in (duration, exits, cw)
            )
            view = clock.reshape(3, 2, 3, 2)
            view[:] = view.mean(axis=-1, keepdims=True)
        exposure = np.stack([duration, exits], axis=1).reshape(len(x), 12)
        target = np.stack([exits, cw], axis=1).reshape(len(x), 12)
    trace = []
    for step in range(1, UPDATES + 1):
        err = (x @ geometry - y) * observed
        gradient = x.T @ err / len(x)
        geometry -= 0.45 * gradient
        loss = dict(
            step=step,
            structure_mse=(err**2).sum() / observed.sum(),
            population_ce=None,
            experiment_mse=None,
            censored_nll=None,
        )
        if active["population"]:
            p = softmax(x[:, :2] @ logits[:2])
            loss["population_ce"] = -(labels * np.log(p)).sum() / len(x)
            g = p - labels
            if active["experiment"]:
                v = (p @ f)[:, None]
                residual = v - measured[:, None]
                g += 4 * residual * p * (f - v)
                loss["experiment_mse"] = (residual**2).mean()
            logits[:2] -= 0.75 * x[:, :2].T @ g / len(x)
        if active["time"]:
            z = x[:, :2] @ clock[:2]
            loss["censored_nll"] = (
                exposure * np.logaddexp(0, z) - target * z
            ).sum() / duration.sum()
            err = exposure / (1 + np.exp(-z)) - target
            clock[:2] -= 1.4 * (x[:, :2].T @ err) / np.maximum(exposure.sum(0), 1)
        if step in (1, 8, 32, 80, UPDATES):
            trace.append(loss)
    if not np.isfinite(w).all():
        raise ValueError("Nonfinite fit")
    return dict(w=w.tolist(), masks=active, support=observed.all(0)[:3].tolist()), trace


def predict(model, c, seed):
    """Return conditional proposals per supported well, optional population, event and wait laws."""
    if not np.isfinite(c) or not -1 <= c <= 1.5:
        raise ValueError("Condition outside the D1 diagnostic range")
    w = np.array(model["w"])
    x = features(c)
    mean, second = np.split(x @ w[:, :6], 2)
    sigma = np.sqrt(np.maximum(second - mean**2, 0.04**2))
    noise = np.random.default_rng([seed, 104]).normal(size=(3, SAMPLES))
    poses = []
    for i, trained in enumerate(model["support"]):
        if not trained:
            poses.append(None)
            continue
        delta = 1.6448536269514722 * sigma[i]
        poses.append(
            dict(
                draws=(mean[i] + sigma[i] * noise[i]).tolist(),
                mean=float(mean[i]),
                interval90=[mean[i] - delta, mean[i] + delta],
            )
        )
    p = None
    if model["masks"]["population"]:
        p = softmax(x[:2] @ w[:2, 6:9]).tolist()
    events = None
    if model["masks"]["time"]:
        h, q = (1 / (1 + np.exp(-x[:2] @ w[:2, 9:]))).reshape(2, 3, 2)
        interval = np.ceil(np.log([0.95, 0.05]) / np.log1p(-h[..., None])).astype(int)
        events = dict(hazard=h.tolist(), clockwise=q.tolist(), wait90=interval.tolist())
    return dict(condition=c, poses=poses, population=p, events=events)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("models", type=Path)
    cli.add_argument("key")
    cli.add_argument("condition", type=float)
    cli.add_argument("--seed", type=int, default=17)
    args = cli.parse_args()
    print(
        json.dumps(
            predict(json.loads(args.models.read_text())[args.key], args.condition, args.seed)
        )
    )
