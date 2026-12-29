"""Stage 2. Runs in a separate tree containing only public code and observed launches."""

import json
import sys
from pathlib import Path

import numpy as np
from design import EARLY, LAGS, SIM, TIMES, contexts
from estimate import RiskTable
from process import advance, analytic, occupancy

from archive import save_json, sha, timer


def predict(fit, ctx, seed):
    rates, cuts = fit.rates, fit.cuts
    n = rates.shape[-1]
    y = analytic(rates, cuts, ctx, TIMES, EARLY)
    ids = np.repeat(np.arange(len(ctx)), SIM)
    ages = np.zeros(len(ids))
    r = np.random.default_rng([seed, 0])
    _, _, path = advance(r, rates, cuts, ctx, ids, ages, LAGS[-1], LAGS)
    r = np.random.default_rng([seed, 1])
    mid, age, _ = advance(r, rates, cuts, ctx, ids, ages, 2)
    end, _, _ = advance(r, rates, cuts, ctx, mid, age, 2)
    y["split"] = occupancy(np.array(ctx)[end, :1], len(ctx), n)[:, 0]
    y["lag"] = occupancy(path, len(ctx), n)
    return dict(**y, cuts=cuts, rates=rates, kind=fit.kind, gains=fit.gains)


def observed(path, task):
    if sha(path) != task["sha256"]:
        raise ValueError("changed observations")
    with np.load(path) as data:
        if set(data.files) != {"duration", "dest", "known"}:
            raise ValueError("undeclared input fields")
        return RiskTable(**data, n=task["n"], history=task["history"])


def freeze(root):
    tasks = json.loads((root / "tasks.json").read_text())
    target = root / "predictions"
    target.mkdir()
    hashes = {}
    for key, task in tasks.items():
        with timer(root, "load_observations", key):
            data = observed(root / "train" / f"{key}.npz", task)
        for arm in ("learned", "fixed"):
            with timer(root, "fit", key, model=arm):
                if arm == "learned":
                    fitted = data.learn()
                else:
                    fitted = data.at(np.full(task["n"], EARLY), "fixed")
            with timer(root, "forecast", key, model=arm):
                y = predict(fitted, contexts(task["n"]), task["seed"])
                file = target / f"{key}_{arm}.npz"
                np.savez_compressed(file, **y)
                hashes[file.name] = sha(file)
    save_json(root / "predictions.json", dict(tasks=sha(root / "tasks.json"), files=hashes))


if __name__ == "__main__":
    freeze(Path(sys.argv[1]))
