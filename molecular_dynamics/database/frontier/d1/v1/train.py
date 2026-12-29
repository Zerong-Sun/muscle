"""Train once per topology, arm and seed. Persist every decoded prediction before scoring."""

import json
from time import perf_counter, process_time

import numpy as np

from . import model
from .panel import ARMS, SEEDS, dump, read, schedules, table


def query(panel, d, esm):
    a = panel[d + "_A"]
    return a, model.encode(a, str(panel[d + "_seq"]), panel[d + "_esm"] if esm else None)


def examples(panel, names, arm, extra, esm=False):
    for d in names:
        a, x = query(panel, d, esm)
        if arm == "G0":
            y = np.zeros((8, len(a), 3))
        else:
            frames = panel[d + "_plain"]
            if d in extra:
                second = {"G1": "plain_b", "G2": "fixed_b", "G5-raw": "raw"}[arm]
                frames = np.concatenate([frames, panel[d + "_" + second]])
            y = model.local(a, frames)
        yield x, y


def plans(names, costs):
    """Reuse the full-data fit in the budget calculation when all second batches fit."""
    full = tuple(names)
    yield "copy", "G0", "copy", (), 0.0
    yield "NN", "G1", "nearest", full, 0.0
    yield "G1-first", "G1", "moment", (), 0.0
    yield "G1-ESM", "G1", "esm", full, 0.0
    for arm in ARMS:
        yield arm + "-flow", arm, "flow", full, 0.0
        chances = {} if arm == "G0" else dict(schedules(names, costs, arm))
        yield arm, arm, "moment", full, chances.pop(full, 0.0)
        for i, (subset, prob) in enumerate(chances.items()):
            yield f"{arm}-budget{i}", arm, "moment", subset, prob


def train(out):
    folds = json.loads((out / "split.json").read_text())
    costs = {(r["domain"], r["op"]): float(r["wall_s"]) for r in read(out / "acquisition.csv")}
    with np.load(out / "panel.npz") as f:
        panel = dict(f)
    pred, weights, jobs, losses = {}, {}, [], []
    for fold, part in folds.items():
        names = part["train"]
        if set(names) & set(part["test"]):
            raise ValueError("leakage")
        for label, arm, method, extra, prob in plans(names, costs):
            for seed in SEEDS:
                key = f"{fold}__{label}__{seed}"
                t, c = perf_counter(), process_time()
                trainable = method not in ("nearest", "copy")
                samples = list(examples(panel, names, arm, extra, method == "esm"))
                flow = method == "flow"
                if trainable:
                    w, curve = model.fit(samples, seed, flow)
                    weights[key] = w
                    losses.extend(dict(job=key, step=k, batch_mse=v) for k, v in curve)
                fit_s = perf_counter() - t
                for d in part["test"]:
                    a, x = query(panel, d, method == "esm")
                    if method == "copy":
                        xyz = np.tile(a, (model.N, 1, 1))
                    elif method == "nearest":
                        xyz = model.neighbor(a, x, samples, seed)
                    else:
                        xyz = model.generate(a, x, w, seed, flow)
                    pred[f"{d}__{label}__{seed}"] = xyz.astype(np.float32)
                wall, cpu = perf_counter() - t, process_time() - c
                first = 0.0 if arm == "G0" else sum(costs[d, "plain"] for d in names)
                second = "plain_b" if arm == "G1" else "fixed_b"
                acquisition = first + (sum(costs[d, second] for d in extra) if first else 0)
                jobs.append(
                    dict(
                        job=key,
                        fold=fold,
                        label=label,
                        arm=arm,
                        method=method,
                        seed=seed,
                        train="|".join(names),
                        test="|".join(part["test"]),
                        second_batch="|".join(extra) if first else "",
                        budget_prob=prob,
                        training_slots=sum(len(y) for _, y in samples),
                        unique_sources=len(names) if not first else 4 * (len(names) + len(extra)),
                        parameters=w.size if trainable else 0,
                        updates=model.STEPS if trainable else 0,
                        samples_per_domain=model.N,
                        preparation_s=sum(costs[d, "prep"] for d in names),
                        acquisition_s=acquisition,
                        fit_wall_s=fit_s,
                        decode_wall_s=wall - fit_s,
                        wall_s=wall,
                        cpu_s=cpu,
                        status="ok",
                    )
                )
    table(out / "jobs.csv", jobs)
    table(out / "loss.csv", losses)
    np.savez_compressed(out / "weights.npz", **weights)
    np.savez_compressed(out / "predictions.npz", **pred)
    dump(
        out / "training.json",
        dict(
            seeds=SEEDS,
            updates=model.STEPS,
            batch=model.BATCH,
            samples=model.N,
            fits=len(weights),
            jobs=len(jobs),
            predictions=len(pred),
            temperature_K=320,
        ),
    )
