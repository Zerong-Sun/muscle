# ruff: noqa: E402
"""Post hoc paired diagnostics, separate from the registered acceptance test."""

from time import perf_counter

START = perf_counter()

import argparse
from pathlib import Path

import analyze24 as a
import numpy as np

r = a.r


def diagnostics(out):
    import report
    from score16 import axes

    assert (out / "measured.json").exists()
    pairs, axis = axes()[1]
    assert len(pairs) == 1155
    with np.load(r.POOL / "pool.npz") as z:
        ca = z["ca"]
        raw = z["starts"][:, ca]

    def classify(x):
        return dict(
            open=int(a.collective.states(x) == 1), score=float(report.score(x, pairs, axis))
        )

    data = []
    for part in ("chosen", "extra"):
        p = out / (part + "-deep")
        with np.load(p / "correction.npz") as f:
            relax = {int(i): x[ca] for i, x in zip(f["ids"], f["relaxed"], strict=True)}
            start = {int(i): x[ca] for i, x in zip(f["ids"], f["starts"], strict=True)}
        with np.load(p / "deep.npz") as f:
            for i, x in zip(f["ids"], f["paths"].reshape(-1, 2, 11, 56, 3), strict=True):
                np.testing.assert_array_equal(relax[i], start[i])
                md = report.score(x, pairs, axis)
                local = a.collective.states(x) == 1
                data.append(
                    dict(
                        id=int(i),
                        part=part,
                        raw=classify(raw[i]),
                        corrected=classify(start[i]),
                        min_final3=float(md[:, -3:].min()),
                        local_final3=int(local[:, -3:].all()),
                        pass_at_least_once=int(((md[:, 1:] >= 0.5) & local[:, 1:]).any()),
                    )
                )
    sums = {
        k: dict(
            open=sum(z[k]["open"] for z in data),
            held=sum(z[k]["score"] >= 0.5 for z in data),
            joint=sum(z[k]["open"] and z[k]["score"] >= 0.5 for z in data),
            maximum=max((z[k]["score"] for z in data), default=None),
        )
        for k in ("raw", "corrected")
    }
    sums["md"] = dict(
        at_least_once=sum(z["pass_at_least_once"] for z in data),
        both_final3=sum(z["local_final3"] and z["min_final3"] >= 0.5 for z in data),
    )
    return dict(n=len(data), summary=sums, records=data)


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("--root", type=Path, default=r.HERE / "results")
    cli.add_argument("--check", action="store_true")
    args = cli.parse_args()
    target = args.root / "followup.json"
    ans = diagnostics(args.root)
    if args.check:
        a.same(ans, r.read(target)["data"])
    else:
        r.save(target, dict(elapsed_s=perf_counter() - START, data=ans))
    print(ans["summary"])
