"""Single-factor follow-up: change only the inclusion rate of non-event windows."""

from pathlib import Path
from zipfile import ZipFile

import numpy as np
from e4.v1.run import TEST, contacts, load
from study import bootstrap, read, write

H = Path(__file__).parent / "results/2026-12-30"


def main():
    manifest = read(H / "r01/windows.csv")
    a = np.load(TEST / "input/prepared.npz")
    rng = np.random.default_rng(117)
    rows = []
    with ZipFile(H / "r01/evidence.zip") as z:
        for d in sorted(a.files):
            for rep in [1, 2]:
                x = load(z, f"{d}-{rep}-full")["x"]
                c, s, *_ = contacts(a[d], x)
                windows = c.reshape(10, 5, -1).mean(1)
                events = np.array(
                    [
                        int(r["event"])
                        for r in manifest
                        if r["domain"] == d and int(r["rep"]) == rep
                    ],
                    bool,
                )
                assert np.array_equal(events, np.r_[False, np.diff(c[:, s])].reshape(10, 5).any(1))
                u = rng.random((256, 10))
                for pi in [0.25, 0.5, 0.75, 1.0]:
                    chosen = events | (u < pi)
                    w = chosen / np.where(events, 1.0, pi)
                    valid = w.sum(1) > 0
                    fit = w[valid] @ windows / w[valid].sum(1, keepdims=True)
                    err = abs(fit - windows.mean(0)).mean(1)
                    rows.append(
                        dict(
                            domain=d,
                            rep=rep,
                            pi=pi,
                            draws=len(u),
                            empty=sum(~valid),
                            windows=chosen.sum(1).mean(),
                            mean_mae=err.mean(),
                            p95=np.quantile(err, 0.95),
                        )
                    )
    write(H / "resample.csv", rows)
    summary = []
    for pi in [0.25, 0.5, 0.75, 1.0]:
        g = [r for r in rows if r["pi"] == pi]
        summary.append(
            dict(
                pi=pi,
                empty=sum(r["empty"] for r in g),
                windows=np.mean([r["windows"] for r in g]),
                **bootstrap(np.array([r["mean_mae"] for r in g]).reshape(4, 2).mean(1)),
            )
        )
    write(H / "sensitivity.csv", summary)


if __name__ == "__main__":
    main()
