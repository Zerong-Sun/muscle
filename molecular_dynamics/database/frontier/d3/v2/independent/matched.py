"""Refit seven equally sized panels directly on purchased frames without a shard cache."""

import json
from pathlib import Path
from time import perf_counter, process_time

import numpy as np

from d3.v2.run import CONFIG, EXTERNAL, REF, development, test
from study import bootstrap, digest, read, record, write

HERE = Path(__file__).parent
RUN = HERE.parent / "results/2026-12-30/r03"
# One fit, same CPU and same frame cap for all arms. Time is measured and charged including misses.
CAP = 0.1


def refit(data, job):
    names = job["selected_domain"].split()
    ti = list(map(int, job["t_index"].split()))
    ri = list(map(int, job["rep"].split()))
    nf = int(job["length"])
    hist = np.zeros((5, 30, 2))
    for name in names:
        b, c = data[name]
        for t in ti:
            y = c[t, ri, :nf].sum((0, 1))
            hist[t, :, 0] += np.bincount(b, y, minlength=30)
            hist[t, :, 1] += np.bincount(b, minlength=30) * len(ri) * nf
    avg = hist.sum(0)
    prior = (avg[:, 0] + 1) / (avg[:, 1] + 2)
    return (hist[..., 0] + 200 * prior) / (hist[..., 1] + 200)


def fit(out):
    data = dict(development())
    costs = read(RUN / "fits.csv")
    rows = []
    order = np.random.default_rng(64).permutation(len(costs))
    for i in order:
        r = costs[i]
        if int(r["frames"]) != 1600:
            continue
        wall, cpu = perf_counter(), process_time()
        pred = refit(data, r)
        elapsed = process_time() - cpu
        rows.append(
            dict(
                config=i % len(CONFIG),
                seed=r["seed"],
                cpu_cap_s=CAP,
                cpu_s=elapsed,
                wall_s=perf_counter() - wall,
                over=int(elapsed > CAP),
                p=" ".join(map(str, pred.ravel())),
            )
        )
    write(out / "direct.csv", rows)
    record(
        out / "locked.json",
        dict(
            predictions=digest(out / "direct.csv"),
            fit=digest(RUN / "fits.csv"),
            code=digest(Path(__file__)),
        ),
    )


def score(out):
    assert json.loads((out / "locked.json").read_text()) == dict(
        predictions=digest(out / "direct.csv"),
        fit=digest(RUN / "fits.csv"),
        code=digest(Path(__file__)),
    )
    pred = read(out / "direct.csv")
    z = np.load(REF)
    base = read(RUN / "ablation.csv")
    detail = []
    for path in sorted(EXTERNAL.glob("*.npz")):
        b, c = test(path, z)
        y = c.mean(2)
        for r in pred:
            k = int(r["config"])
            p = np.fromstring(r["p"], sep=" ").reshape(5, 30)[:, b]
            actual = abs(p[:, None] - y)[..., b >= 15].mean()
            old = [
                float(v["near"])
                for v in base
                if v["arm"] == "full"
                and v["domain"] == path.stem
                and v["seed"] == r["seed"]
                and tuple(
                    int(v[w]) for w in ("domains", "temperatures", "replicas", "length")
                )
                == CONFIG[k]
            ]
            assert len(old) == 1 and abs(actual - old[0]) < 1e-12
            detail.append(dict(domain=path.stem, seed=r["seed"], config=k, near=actual))
    write(out / "heldout.csv", detail)
    curve = []
    for k in sorted({r["config"] for r in detail}):
        group = [r for r in pred if int(r["config"]) == k]
        costs = [float(r["cpu_s"]) for r in group]
        domain_means = (
            np.array([r["near"] for r in detail if r["config"] == k])
            .reshape(4, 8)
            .mean(1)
        )
        curve.append(
            dict(
                config=k,
                selection="x".join(map(str, CONFIG[k])),
                fits=len(group),
                missed=sum(int(r["over"]) for r in group),
                cpu_median_s=np.median(costs),
                cpu_max_s=max(costs),
                **bootstrap(domain_means),
            )
        )
    write(out / "equal.csv", curve)


if __name__ == "__main__":
    import sys

    {"fit": fit, "score": score}[sys.argv[1]](HERE)
