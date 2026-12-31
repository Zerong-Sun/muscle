"""Post-hoc orthogonal decomposition of the 13-class score. No refit."""

import argparse
import csv
from pathlib import Path

import numpy as np

if __package__:
    from .run25 import save
else:
    from run25 import save


def parts(predictions):
    z = np.array([[float(r[f"p{i}"]) for i in range(13)] for r in predictions])
    y = np.eye(13)[[int(r["observed_class"]) for r in predictions]]
    delta = (z[:, :12] - y[:, :12]).reshape(-1, 3, 4)
    time = (z[:, 12] - y[:, 12]) ** 2 + np.sum(delta.sum(2) ** 2, axis=1) / 4
    mark = ((delta - delta.mean(2, keepdims=True)) ** 2).sum(axis=(1, 2))
    np.testing.assert_allclose(time + mark, [float(r["joint"]) for r in predictions], atol=1.0e-13)
    return time, mark


def decompose(folder):
    with (folder / "predictions.csv").open() as f:
        rows = list(csv.DictReader(f))
    table = []
    for domain, mode, method in sorted({(r["domain"], r["mode"], r["method"]) for r in rows}):
        subset = [
            r for r in rows if (r["domain"], r["mode"], r["method"]) == (domain, mode, method)
        ]
        time, mark = parts(subset)
        w = np.array([1 / sum(s["replica"] == r["replica"] for s in subset) for r in subset])
        w /= w.sum()
        table.append(
            dict(
                domain=domain,
                mode=mode,
                method=method,
                time_term=w @ time,
                mark_term=w @ mark,
                joint=w @ (time + mark),
            )
        )
    with (folder / "episodes.csv").open() as f:
        episodes = list(csv.DictReader(f))
    channels = []
    for domain in sorted({r["domain"] for r in episodes}):
        for state in ("-1", "1"):
            for split in ("train", "test"):
                marks = [
                    int(r["mark"])
                    for r in episodes
                    if r["domain"] == domain
                    and r["event"] == "True"
                    and r["state"] == state
                    and (int(r["replica"]) < 2) == (split == "train")
                ]
                channels.append(
                    dict(
                        domain=domain,
                        origin=state,
                        split=split,
                        events=len(marks),
                        first=marks.count(0),
                        second=marks.count(1),
                        third=marks.count(2),
                        tied=marks.count(3),
                    )
                )
    return table, channels


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder", type=Path)
    folder = p.parse_args().folder
    rows, counts = decompose(folder)
    save(folder / "components.csv", rows)
    save(folder / "channels.csv", counts)
