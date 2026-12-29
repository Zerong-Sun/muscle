"""Secondary per-domain intervals and budget deltas from the sealed temperature panel."""

import argparse
from pathlib import Path

import numpy as np

from . import experiment as e


def audit(run, out):
    e.verify(run)
    out.mkdir(exist_ok=False, parents=True)
    draws = np.random.default_rng(90210)
    seeds = draws.integers(3, size=(2000, 3))
    detail = []
    with (
        np.load(run / "train.npz") as train,
        np.load(run / "test.npz") as test,
        np.load(run / "predictions.npz") as p,
    ):
        for row in e.records():
            d = row["domain"]
            native = train[d + "_pairs"][:, 2] < 0.8
            y = np.unpackbits(test[d], axis=-1, count=len(native)).mean(2)
            reps = draws.integers(5, size=(2000, 2, 5))
            for arm in e.ARMS:
                prev = None
                for n in e.BUDGET:
                    pred = np.stack([p[e.name(d, n, s, arm)] for s in e.SEEDS])
                    err = np.abs(pred[:, :, None] - y[None])
                    obs = np.diff(y.mean(1), axis=0)
                    response = np.abs(pred[:, 1] - pred[:, 0] - obs).mean()
                    point = np.array([err[..., native].mean(), err[..., ~native].mean(), response])
                    interval = e.boot(pred, y, native, reps, seeds)
                    for k, m in enumerate(e.METRICS):
                        lo, hi = np.quantile(interval[:, k], [0.025, 0.975])
                        detail.append(
                            dict(
                                domain=d,
                                n=n,
                                arm=arm,
                                metric=m,
                                mean=point[k],
                                lo95=lo,
                                hi95=hi,
                                delta_from_previous=point[k] - prev[k] if prev is not None else "",
                            )
                        )
                    prev = point
    e.write(out / "domains.csv", detail)
    e.dump(
        out / "sources.json",
        dict(
            audit=e.sha(Path(__file__)),
            receipt=e.sha(run / "receipt.json"),
            domains=e.sha(out / "domains.csv"),
        ),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    audit(args.run, args.out)
