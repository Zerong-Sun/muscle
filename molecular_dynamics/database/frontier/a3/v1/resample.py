"""Paired simulation-seed intervals. Run only after the main review."""

import argparse
import itertools
from pathlib import Path

import numpy as np

from .predict import METHODS, SEEDS, read, table

RUN = Path(__file__).parent / "results/2026-12-29/run-01"


def intervals():
    indexes = list(itertools.product(range(len(SEEDS)), repeat=len(SEEDS)))
    data = read(RUN / "predictions.csv")
    obs = [r for r in read(RUN / "observables.csv") if r["r0_nm"] == "5.0"]
    forecasts = {(p["id"], p["method"], int(p["seed"])): float(p["fret_5"]) for p in data}
    rows = []
    for row in obs:
        target, name, method = float(row["holdout_e"]), row["id"], row["method"]
        samples = {}
        for arm in METHODS:
            estimates = np.array([forecasts[name, arm, s] for s in SEEDS])
            samples[arm] = abs(estimates[indexes].mean(axis=1) - target)
        ae = samples[method]
        delta = ae - samples["prior"]
        lo, hi = np.quantile(ae, [0.025, 0.975])
        left, right = np.quantile(delta, [0.025, 0.975])
        if not np.isclose(ae[indexes.index(tuple(range(len(SEEDS))))], float(row["holdout_ae"])):
            raise ValueError(name)
        rows.append(
            dict(
                id=name,
                method=method,
                draws=len(delta),
                ae=float(row["holdout_ae"]),
                ae_lo=lo,
                ae_hi=hi,
                delta_vs_prior_lo=left,
                delta_vs_prior_hi=right,
            )
        )
    return rows


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    dest = RUN / "seed_intervals.csv"
    intervals_out = intervals()
    if parser.parse_args().check:
        for old, new in zip(read(dest), intervals_out, strict=True):
            for key, value in new.items():
                if isinstance(value, str):
                    if old[key] != value:
                        raise ValueError(key)
                elif abs(float(old[key]) - value) > 1e-8:
                    raise ValueError(key)
    else:
        table(dest, intervals_out)
