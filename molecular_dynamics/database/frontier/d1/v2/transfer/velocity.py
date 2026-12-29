"""Same prepared A, held launch seeds only. The five training roots are deliberately seen."""

import json
import sys
from pathlib import Path
from time import perf_counter, process_time

import numpy as np

from ...v1 import panel, score
from .predict import predict, templates


def run(base, dest):
    dest.mkdir()
    fit = base / "fit"
    panel.check(fit, json.loads((fit / "freeze.json").read_text())["files"])
    ledger, arrays = [], {}
    with np.load(fit / "weights.npz") as w:
        for d, (seq, a) in templates().items():
            for arm in panel.ARMS:
                for seed in panel.SEEDS:
                    t, c = perf_counter(), process_time()
                    k = f"{arm}__{seed}"
                    arrays[d + "__" + k] = predict(seq, 320, w[k], seed, start=a)
                    ledger.append(
                        dict(
                            domain=d,
                            arm=arm,
                            seed=seed,
                            wall_s=perf_counter() - t,
                            cpu_s=process_time() - c,
                        )
                    )
    panel.table(dest / "jobs.csv", ledger)
    np.savez_compressed(dest / "predictions.npz", **arrays)
    panel.dump(dest / "freeze.json", dict(files={p.name: panel.sha(p) for p in dest.iterdir()}))


def evaluate(dest, output):
    panel.check(dest, json.loads((dest / "freeze.json").read_text())["files"])
    rows = []
    with np.load(dest / "predictions.npz") as arrays, np.load(panel.ARCHIVE) as ref:
        for r in panel.read(dest / "jobs.csv"):
            d, arm, seed = r["domain"], r["arm"], r["seed"]
            pred = arrays[f"{d}__{arm}__{seed}"].astype(float)
            values, _, _, _ = score.measure(ref[d + "_initial"], pred, ref[d + "_refs"])
            for k, vec in enumerate(values):
                rows.append(
                    dict(
                        domain=d,
                        arm=arm,
                        seed=seed,
                        velocity=21901 + k,
                        **dict(zip(score.METRICS, vec, strict=True)),
                    )
                )
    panel.table(output / "scores.csv", rows)
    results = []
    for arm in panel.ARMS:
        for domain in sorted({r["domain"] for r in rows}):
            sub = [r for r in rows if r["arm"] == arm and r["domain"] == domain]
            for m in score.METRICS:
                arr = np.array([r[m] for r in sub]).reshape(3, 2)
                ss = np.indices((3, 3, 3)).reshape(3, -1).T
                rr = np.indices((2, 2)).reshape(2, -1).T
                vals = arr[ss[:, None, :, None], rr[None, :, None, :]].mean((2, 3))
                lo, hi = np.quantile(vals, [0.025, 0.975])
                results.append(
                    dict(domain=domain, arm=arm, metric=m, mean=arr.mean(), lo95=lo, hi95=hi)
                )
    panel.table(output / "domains.csv", results)


if __name__ == "__main__":
    root = Path(sys.argv[1])
    if sys.argv[2] == "sample":
        run(root, root / "velocity")
    elif sys.argv[2] == "score":
        evaluate(root / "velocity", root / "velocity")
