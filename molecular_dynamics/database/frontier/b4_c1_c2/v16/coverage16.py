"""Post hoc exact comparison of fixed row and column quotas in the frozen V16 pool."""

# ruff: noqa: E402
from time import perf_counter

START = perf_counter()

import itertools

import numpy as np
import trial16 as t


def compare(rows):
    configs = np.asarray(list(itertools.product(range(6), repeat=4)))
    samples = t.INCIDENCE[configs]
    fixed = samples[(samples.sum(1) == 2).all(1)].reshape(-1, 16)
    assert fixed.shape == (90, 16)
    np.testing.assert_allclose(fixed.mean(0), 0.5)
    modes = {}
    for mode in t.MODES:
        p = np.array([float(row["p_" + mode]) for row in rows]).reshape(4, 4)
        draws = np.array([int(row["pick_" + mode]) for row in rows]).reshape(4, 4)
        modes[mode] = dict(
            observed=draws.sum(0).tolist(),
            expected=p.sum(0).tolist(),
            miss_stage_probability=np.prod(1 - p, axis=0).tolist(),
        )
    y = np.array([int(row["truth_local"]) for row in rows])
    latency = np.array([float(row["cold_s"]) for row in rows])
    estimates = fixed @ y / 8
    np.testing.assert_allclose(estimates.mean(), y.mean())
    return dict(
        mode=modes,
        actual_by_slot=y.reshape(4, 4).sum(0).tolist(),
        equal_rows_and_columns=dict(
            n=len(fixed),
            expected_count=float((fixed @ y).mean()),
            variance=float(estimates.var()),
            minimum_count=int((fixed @ y).min()),
            maximum_count=int((fixed @ y).max()),
            expected_propagation_s=float((fixed @ latency).mean()),
        ),
    )


if __name__ == "__main__":
    details = compare(t.rows(t.HERE / "analysis/candidates.csv"))
    details["separate_analysis_s"] = perf_counter() - START
    t.v.save(t.HERE / "coverage.json", details)
