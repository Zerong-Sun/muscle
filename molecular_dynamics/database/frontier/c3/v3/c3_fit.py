# ruff: noqa: I001
"""Blind fit. Packets contain observations, number of states and a forecast seed."""

import sys
from pathlib import Path

import numpy as np
from c3_shared import AGES, MIN_OBS, checksum, read, save_json, sha, timer
from design import contexts
from estimate import RiskTable, likelihood
from blind import predict  # noqa: I001


def select(raw, n):
    if set(raw) != {"duration", "dest", "known"}:
        raise ValueError("unexpected observation fields")
    try:
        complete = RiskTable(**raw, n=n, history=True)
    except ValueError as exc:
        if str(exc) != "insufficient observed exits":
            raise
        return None, "insufficient_events", None
    pooled = RiskTable(**raw, n=n, history=False)
    proposals = []
    for risk in (pooled, complete):
        fit = risk.learn()
        base = sum(
            2 * likelihood(count[-1], time[-1]) - (n - 1) * np.log(len(t))
            for t, time, count in risk.records
        )
        proposals.append((base + max(0, *fit.gains), fit))
    history = proposals[1][0] > proposals[0][0]
    fit = proposals[int(history)][1]
    info = np.asarray([x[0] for x in proposals])
    if not np.isfinite(info).all() or (fit.rates.sum(2) <= 0).any():
        return None, "invalid_fit", None
    if n > 2 and np.any((fit.rates.sum(1) > 0).sum(1) < n - 1):
        return None, "unobserved_channel", None
    return fit, "history" if history else "pooled", info


def fit_one(raw, n, seed):
    fit, choice, criteria = select(raw, n)
    risk = np.array([((raw["duration"] > a) & raw["known"]).sum(1) for a in AGES])
    if fit is None:
        return dict(choice=choice, support=risk, ok=False)
    y = predict(fit, contexts(n), seed)
    if n > 2 and not np.isfinite(y["corr"]).all():
        return dict(choice="undefined_correlation", support=risk, ok=False)
    if np.any(risk[0] < MIN_OBS):
        raise ValueError("inconsistent observed count")
    return dict(**y, choice=choice, criteria=criteria, support=risk, ok=True)


def run(dest):
    tasks = read(dest / "tasks.json")
    output = dest / "forecasts"
    output.mkdir()
    for key, meta in tasks.items():
        if set(meta) != {"sha256", "n", "seed"}:
            raise ValueError("nonpublic metadata")
        packet = dest / "train" / f"{key}.npz"
        if sha(packet) != meta["sha256"]:
            raise ValueError("changed training file")
        with timer(dest, "blind_fit_predict", key):
            with np.load(packet) as z:
                y = fit_one(dict(z), meta["n"], meta["seed"])
            np.savez_compressed(output / packet.name, **y)
    save_json(dest / "predictions.json", checksum(dest, output.glob("*.npz")))


if __name__ == "__main__":
    run(Path(sys.argv[1]))
