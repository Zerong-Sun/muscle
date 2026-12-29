"""Measure separate A3 forward runs, without the shared prior cache used in run-01."""

import argparse
import json
import time
from pathlib import Path

import numpy as np

from .. import forward as f
from .. import predict as p

RELEASE = p.HERE / "results/2026-12-29/run-01"


def measured():
    targets = p.by_id(p.FIT, "rg_nm", "x_pt")
    frozen = json.loads((RELEASE / "freeze.json").read_text())
    if frozen != p.receipt(RELEASE):
        raise ValueError("changed measurements, models or predictions")
    results = []
    for name, rg in targets.items():
        for seed in f.SEEDS:
            for method in p.METHODS:
                start, cpu = time.perf_counter_ns(), time.process_time_ns()
                xyz = f.chain(seed, rg if method == "guided" else f.PRIOR_RG)
                rg2, d = f.geometry(xyz)
                w = (
                    f.minimum_kl(rg2, rg)
                    if method == "reweighted"
                    else np.full(f.FRAMES, 1 / f.FRAMES)
                )
                curve = w @ f.debye(xyz)
                hist = f.histogram(d, w)
                eff = {f"fret_{r0:g}": w @ f.fret(d, r0) for r0 in p.SCALES}
                preds = {
                    "pred_rg_nm": np.sqrt(w @ rg2),
                    "ess": 1 / (w @ w),
                    "tail": w @ (d <= f.TAIL_NM),
                    "mean_end_nm": w @ d,
                    **eff,
                    **{f"I_{q:g}": v for q, v in zip(f.Q, curve, strict=True)},
                    **{f"from_{i}_nm": v for i, v in enumerate(hist)},
                }
                results.append(
                    dict(
                        id=name,
                        seed=seed,
                        method=method,
                        frames=f.FRAMES,
                        wall_ns=time.perf_counter_ns() - start,
                        cpu_ns=time.process_time_ns() - cpu,
                        **preds,
                    )
                )
    return results


def verify(records):
    def key(r):
        return r["id"], int(r["seed"]), r["method"]

    predictions = {key(r): r for r in p.read(RELEASE / "predictions.csv")}
    bins = {key(r): r for r in p.read(RELEASE / "distances.csv")}
    if (
        len(records) != 180
        or len(predictions) != 180
        or {key(r) for r in records} != predictions.keys()
        or bins.keys() != predictions.keys()
    ):
        raise ValueError("not a full paired replay")
    checks = (
        "pred_rg_nm",
        "ess",
        "tail",
        "mean_end_nm",
        *(f"fret_{r:g}" for r in p.SCALES),
        *(f"I_{q:g}" for q in f.Q),
        *(f"from_{i}_nm" for i in range(16)),
    )
    for row in records:
        if int(row["frames"]) != f.FRAMES or min(int(row[t]) for t in ("wall_ns", "cpu_ns")) <= 0:
            raise ValueError("invalid costs")
        base = predictions[key(row)] | bins[key(row)]
        np.testing.assert_allclose(
            [float(row[c]) for c in checks], [float(base[c]) for c in checks], rtol=0, atol=1e-8
        )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("path", type=Path)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    if args.verify:
        verify(p.read(args.path))
    else:
        data = measured()
        verify(data)
        p.table(args.path, data)
