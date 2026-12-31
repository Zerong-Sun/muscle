"""Post-hoc sanity check: are the estimates better than using no dynamics data?"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
from pathlib import Path

import numpy as np

if __package__:
    from . import forecast32 as f
else:
    import forecast32 as f

PRIORS = {
    "half": np.r_[np.full(12, 1 / 24), 0.5],
    "flat": np.full(13, 1 / 13),
    "hold": np.r_[np.zeros(12), 1.0],
}


def load(path):
    with path.open() as h:
        return list(csv.DictReader(h))


def run(directory):
    source = f.HERE.parent / "v25/results/predictions.csv"
    old = load(source)
    predictions = load(directory / "predictions.csv")
    records = []
    for domain in f.DOMAINS:
        for rep in (2, 3, 4):
            by_query = [
                r
                for r in old
                if r["domain"] == domain and r["mode"] == "history" and int(r["replica"]) == rep
            ]
            queries = [r for r in by_query if r["method"] == "context"]
            y = np.eye(13)[[int(r["observed_class"]) for r in queries]]
            fixed = [
                r
                for r in predictions
                if r["domain"] == domain
                and r["split"] == "fixed"
                and int(r["replica"]) == rep
                and r["task"] != "occupancy"
            ]
            entries = {}
            for method in ("context", "constant"):
                original = [r for r in by_query if r["method"] == method]
                assert [(r["start"], r["observed_class"]) for r in original] == [
                    (r["start"], r["observed_class"]) for r in queries
                ]
                entries["v25_" + method] = np.array(
                    [[float(r[f"p{k}"]) for k in range(13)] for r in original]
                )
            for key in PRIORS:
                entries[key] = np.broadcast_to(PRIORS[key], y.shape)
            for method in ("equal", "pooled", "shrink", "hierarchy"):
                source_rows = {r["task"]: r for r in fixed if r["method"] == method}
                series = np.empty_like(y)
                for state, task in (("-1", "closed"), ("1", "open")):
                    mask = np.array([r["state"] == state for r in queries])
                    baseline = source_rows[task]
                    assert mask.sum() == int(baseline["n"])
                    np.testing.assert_array_equal(
                        y[mask].sum(axis=0), json.loads(baseline["target_counts"])
                    )
                    series[mask] = json.loads(baseline["forecast"])
                entries[method] = series
            for method, p in entries.items():
                np.testing.assert_allclose(p.sum(axis=1), 1.0)
                records.append(
                    dict(
                        domain=domain,
                        replica=rep,
                        method=method,
                        n=len(y),
                        joint_brier=((y - p) ** 2).sum(axis=1).mean(),
                        first_brier=((y[:, 12] - p[:, 12]) ** 2).mean(),
                    )
                )
    results = []
    for domain in (*f.DOMAINS, "all"):
        for method in entries:
            chosen = [
                r
                for r in records
                if (domain == "all" or r["domain"] == domain) and r["method"] == method
            ]
            results.append(
                dict(
                    domain=domain,
                    method=method,
                    joint_brier=np.mean([r["joint_brier"] for r in chosen]),
                    first_brier=np.mean([r["first_brier"] for r in chosen]),
                )
            )
    f.save(directory / "null_replicas.csv", records)
    f.save(directory / "null_scores.csv", results)
    comparisons = []
    for split in ("fixed", "loo"):
        new = []
        for r in predictions:
            if (
                r["split"] != split
                or r["method"] != "equal"
                or r["task"] == "occupancy"
                or not int(r["n"])
            ):
                continue
            y = np.array(json.loads(r["target_counts"])) / int(r["n"])
            for method, p in PRIORS.items():
                new.append(
                    dict(
                        domain=r["domain"],
                        replica=int(r["replica"]),
                        task=r["task"],
                        split=split,
                        method=method,
                        n=int(r["n"]),
                        inside=0,
                        error=((p - y) ** 2).sum(),
                        first_error=(p[12] - y[12]) ** 2,
                        brier=((p - y) ** 2).sum() + 1.0 - y @ y,
                        first_brier=(p[12] - y[12]) ** 2 + y[12] * (1 - y[12]),
                    )
                )
        for row in f.aggregate(new):
            if row["split"] == split:
                row.pop("inside")
                comparisons.append(row)
    f.save(directory / "null_frequencies.csv", comparisons)
    f.dump(
        directory / "null_source.json", dict(sha256=hashlib.sha256(source.read_bytes()).hexdigest())
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder", type=Path)
    run(p.parse_args().folder)
