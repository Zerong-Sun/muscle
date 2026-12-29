"""Read fixed forecasts first. No fitting or generation in the scoring process."""

import argparse
import json
import math
from pathlib import Path
from tempfile import TemporaryDirectory
from time import perf_counter, process_time

import numpy as np

from . import model, process
from .fit import HERE, RUN, charge, file_hash, table, write_json

PAIRS = [
    ("G1", "G0"),
    ("G2", "G1"),
    ("G2", "G5-raw"),
    ("G3", "G3-label"),
    ("G4", "G3"),
    ("G4", "G5-time"),
    ("G4", "G4-no-entry"),
]
LAGS = (1, 4, 16)


def cross(y, p):
    return -y * np.log(p) - (1 - y) * np.log1p(-p)


def event_scores(h, q, event):
    a, b = np.array(event["hazard"]), np.array(event["clockwise"])
    mat, estimate = process.transition(h, q), process.transition(a, b)
    lo, hi = np.moveaxis(event["wait90"], -1, 0)
    cov = (1 - h) ** (lo - 1) - (1 - h) ** hi
    exit_prob = 1 - (1 - h) ** process.TICKS
    nll = exit_prob / h * cross(h, a) + exit_prob * cross(q, b)
    row = dict(
        censored_nll=nll.mean(),
        direction_tv=abs(q - b).mean(),
        log_wait_mae=abs(np.log(h / a)).mean(),
        wait_coverage90=cov.mean(),
        wait_width=(hi - lo + 1).mean(),
    )
    for lag in LAGS:

        def marginal(p, lag=lag):
            return np.linalg.matrix_power(p, lag).reshape(6, 3, 2).sum(-1)

        row[f"lag{lag}_tv"] = abs(marginal(mat) - marginal(estimate)).sum(1).mean() / 2
        row[f"survival{lag}_mae"] = abs((1 - h) ** lag - (1 - a) ** lag).mean()
    return row


def assess(pred, truth):
    mu, p, h, q = truth
    matched = np.zeros(3)
    mean_errors, coverage, width = [], [], []
    for i, pose in enumerate(pred["poses"]):
        if pose is None:
            continue
        x = np.array(pose["draws"])
        if len(x) != model.SAMPLES or not np.isfinite(x).all():
            raise ValueError("Missing samples")
        matched[i] = np.mean(abs(x - mu[i]) <= 0.5)
        mean_errors.append(abs(pose["mean"] - mu[i]))
        lo, hi = pose["interval90"]
        z = process.SIGMA[i] * math.sqrt(2)
        coverage.append((math.erf((hi - mu[i]) / z) - math.erf((lo - mu[i]) / z)) / 2)
        width.append(hi - lo)
    row = dict(
        support=len(coverage) / 3,
        miss_or_abstain=1 - matched.mean(),
        geometry_mae=np.mean(mean_errors),
        coordinate_coverage90=np.mean(coverage),
        coordinate_width=np.mean(width),
        population_enabled=int(pred["population"] is not None),
        clock_enabled=int(pred["events"] is not None),
    )
    if pred["population"] is not None:
        estimate = np.array(pred["population"])
        delta = estimate - p
        unmatched = estimate @ (1 - matched)
        row.update(
            population_tv=abs(delta).sum() / 2,
            rare_mae=abs(delta[np.argmin(p)]),
            held_forward_mae=abs(delta @ process.G),
            unmatched_mass=unmatched,
            joint_tv=(abs(estimate * matched - p).sum() + unmatched) / 2,
        )
    if pred["events"] is not None:
        row.update(event_scores(h, q, pred["events"]))
    return row


def checked(out):
    freeze = json.loads((out / "freeze.json").read_text())
    for path, name in ((out, "files"), (HERE, "code")):
        for k, v in freeze[name].items():
            if file_hash(path / k) != v:
                raise ValueError(f"Changed forecast input: {k}")
    if set(freeze["training"]) & set(freeze["held"]):
        raise ValueError("Training/evaluation overlap")
    pred = json.loads((out / "predictions.json").read_text())
    expected = {f"{b}/{a}/{s}" for b in model.MATCH for a in model.FEES for s in model.SEEDS}
    if set(pred) != expected:
        raise ValueError("Missing paired run")
    for key, pair in pred.items():
        if [r["condition"] for r in pair] != list(process.TEST):
            raise ValueError("Missing held condition")
        masks = model.masks(key.split("/")[1])
        for row in pair:
            for field, flag in (("population", "population"), ("events", "time")):
                if (row[field] is not None) != masks[flag]:
                    raise ValueError("Inactive output escaped")
    return pred


def score(out, dest):
    predictions = checked(out)
    truth = [process.truth(c) for c in process.TEST]
    rows = []
    values = {}
    for key, pair in predictions.items():
        budget, arm, seed = key.split("/")
        response = {}
        if pair[0]["population"] is not None:
            delta = np.array([r["population"] for r in pair]) - np.array([z[1] for z in truth])
            response = {"response_tv": abs(delta[1] - delta[0]).sum() / 2}
        for pred, t in zip(pair, truth, strict=True):
            u = pred["condition"]
            metrics = assess(pred, t)
            if u == process.TEST[-1]:
                metrics.update(response)
            rows.append(dict(job=key, budget=budget, arm=arm, seed=seed, condition=u, **metrics))
            values[budget, arm, int(seed), u] = metrics
    draws = np.random.default_rng(27271).integers(len(model.SEEDS), size=(10000, len(model.SEEDS)))
    totals = []
    for budget in model.MATCH:
        for u in process.TEST:
            for a, b in [*((k, None) for k in model.FEES), *PAIRS]:
                keys = set(values[budget, a, model.SEEDS[0], u])
                if b:
                    keys &= set(values[budget, b, model.SEEDS[0], u])
                for metric in sorted(keys):
                    x = np.array([values[budget, a, s, u][metric] for s in model.SEEDS])
                    if b:
                        x -= np.array([values[budget, b, s, u][metric] for s in model.SEEDS])
                    lo, hi = np.quantile(x[draws].mean(1), [0.025, 0.975])
                    totals.append(
                        dict(
                            budget=budget,
                            condition=u,
                            arm=a,
                            baseline=b,
                            metric=metric,
                            mean=x.mean(),
                            lo95=lo,
                            hi95=hi,
                        )
                    )
    dest.mkdir(parents=True, exist_ok=False)
    table(dest / "scores.csv", rows)
    table(dest / "intervals.csv", totals)
    write_json(
        dest / "truth.json",
        [
            dict(
                condition=u,
                mean=m.tolist(),
                probability=p.tolist(),
                hazard=h.tolist(),
                clockwise=q.tolist(),
            )
            for u, (m, p, h, q) in zip(process.TEST, truth, strict=True)
        ],
    )


def main(out, verify):
    t, c = perf_counter(), process_time()
    destination = out / "results"
    if not verify:
        score(out, destination)
        write_json(
            out / "receipt.json",
            dict(
                freeze=file_hash(out / "freeze.json"),
                score=file_hash(Path(__file__)),
                files={p.name: file_hash(p) for p in destination.iterdir()},
                **charge(t, c),
            ),
        )
        return
    proof = json.loads((out / "receipt.json").read_text())
    if proof["freeze"] != file_hash(out / "freeze.json") or proof["score"] != file_hash(
        Path(__file__)
    ):
        raise ValueError("Archive changed")
    with TemporaryDirectory() as td:
        temp = Path(td) / "results"
        score(out, temp)
        for path in (destination, temp):
            if {p.name: file_hash(p) for p in path.iterdir()} != proof["files"]:
                raise ValueError("Scoring mismatch")
    print("Verified two held conditions, 144 fits and 288 rows")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path, nargs="?", default=RUN)
    parser.add_argument("--verify", action="store_true")
    options = parser.parse_args()
    main(options.out, options.verify)
