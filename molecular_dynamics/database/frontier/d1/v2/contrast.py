"""Score the fixed-weight experiment using the v1 intervals and metrics."""

from pathlib import Path
from tempfile import TemporaryDirectory
import sys
import numpy as np
from ..v1 import panel, score
from .correlated import OLD


def compare(out, dest):
    dest.mkdir(parents=True)
    now, folds = score.collect(out, dest)
    score.aggregate(now, folds, dest)
    with TemporaryDirectory() as tmp:
        prev, _ = score.collect(OLD, Path(tmp))
    paired = []
    boot = score.draws(folds)
    for label in panel.ARMS + ("G1-matched", "G2-matched", "G5-raw-matched"):
        diff = np.array(
            [
                [now[label, d, s] - prev[label, d, s] for s in panel.SEEDS]
                for f in folds.values()
                for d in f["test"]
            ]
        )
        dmean = np.mean(
            [
                np.mean(
                    [now[label, d, s] - prev[label, d, s] for d in f["test"] for s in panel.SEEDS],
                    axis=(0, 1),
                )
                for f in folds.values()
            ],
            axis=0,
        )
        ci = np.quantile(boot @ diff.reshape(-1, len(score.KEYS)), [0.025, 0.975, 0.9875], axis=0)
        for k, m in enumerate(score.KEYS):
            paired.append(
                dict(
                    label=label,
                    metric=m,
                    delta=dmean[k],
                    lo95=ci[0, k],
                    hi95=ci[1, k],
                    upper95_joint=ci[2, k] if k < 4 else "",
                )
            )
    panel.table(dest / "noise.csv", paired)


if __name__ == "__main__":
    run = Path(sys.argv[1])
    compare(run, run / "results")
