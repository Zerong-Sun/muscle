"""Fit only the Guinier channel, then freeze all forward predictions."""

import argparse
import csv
import hashlib
import json
import platform
import time
from pathlib import Path

import numpy as np
import scipy

from .forward import (
    BANDS,
    FRAMES,
    R0,
    SEEDS,
    TAIL_NM,
    Q,
    chain,
    debye,
    fret,
    geometry,
    histogram,
    minimum_kl,
)

HERE = Path(__file__).resolve().parent
FIT = HERE / "inputs/guinier.csv"
SCALES = (4.5, R0, 5.5, 6.0)
METHODS = ("prior", "guided", "reweighted")
FROZEN = ("predictions.csv", "distances.csv", "weights.csv", "choice.json")


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def cleaned(value):
    if isinstance(value, float | np.floating):
        if not np.isfinite(value):
            raise ValueError("Invalid number")
        return round(float(value), 10)
    return value


def table(path, records):
    with path.open("x", newline="") as stream:
        w = csv.DictWriter(stream, fieldnames=records[0], lineterminator="\n")
        w.writeheader()
        for row in records:
            w.writerow({k: cleaned(v) for k, v in row.items()})


def dump(path, obj):
    data = json.dumps(obj, indent=2, sort_keys=True, allow_nan=False)
    with path.open("x") as stream:
        stream.write(data + "\n")


def read(path):
    with path.open() as stream:
        return list(csv.DictReader(stream))


def by_id(path, field, coord):
    rows = read(path)
    values = {}
    for row in rows:
        name = row["id"]
        if row.keys() != {"id", "buffer", coord, field} or not name.startswith(row["buffer"]):
            raise ValueError("Channel or condition mismatch")
        val = float(row[field])
        if name in values or not np.isfinite(val) or row["buffer"] != name[0]:
            raise ValueError("Duplicate or invalid measurement")
        values[name] = val
    if set(values) != {f"{b}{i:02}" for b, n in [("D", 8), ("N", 7)] for i in range(1, n + 1)}:
        raise ValueError("Unexpected panel")
    return values


def receipt(out):
    return {
        "guinier": digest(FIT),
        "sources": {
            p: digest(HERE / p) for p in ("predict.py", "forward.py", "score.py", "extract.py")
        },
        "predictions": {p: digest(out / p) for p in FROZEN},
    }


def predict(out):
    start, cpu = time.perf_counter(), time.process_time()
    fit = by_id(FIT, "rg_nm", "x_pt")
    out.mkdir(parents=True, exist_ok=False)
    forecasts, bins, weights = [], [], []
    uniform = np.full(FRAMES, 1 / FRAMES)
    for seed in SEEDS:
        prior = chain(seed)
        base, d = geometry(prior)
        prior_i = debye(prior)
        for name, target in fit.items():
            proposed = chain(seed, target)
            alt, end = geometry(proposed)
            for method, g, r, intensity, w in (
                ("prior", base, d, prior_i, uniform),
                ("guided", alt, end, debye(proposed), uniform),
                ("reweighted", base, d, prior_i, minimum_kl(base, target)),
            ):
                key = {"id": name, "buffer": name[0], "seed": seed, "method": method}
                if method == "reweighted":
                    weights.extend(
                        dict(id=name, seed=seed, index=j, mass=m) for j, m in enumerate(w)
                    )
                curve = w @ intensity
                if abs(-3 * np.log(curve[1]) / Q[1] ** 2 - w @ g) > 0.02:
                    raise ArithmeticError("Low-q check")
                bins.append({**key, **{f"from_{j}_nm": m for j, m in enumerate(histogram(r, w))}})
                forecasts.append(
                    {
                        **key,
                        "fitted_rg_nm": target,
                        "pred_rg_nm": np.sqrt(w @ g),
                        "naive_rg_nm": w @ np.sqrt(g),
                        "ess": 1 / (w @ w),
                        "tail": w @ (r <= TAIL_NM),
                        "mean_end_nm": w @ r,
                        "naive_eff": float(fret(w @ r)),
                        **{f"fret_{r0:g}": w @ fret(r, r0) for r0 in SCALES},
                        **{f"I_{qi:g}": v for qi, v in zip(Q, curve, strict=True)},
                    }
                )
    table(out / "predictions.csv", forecasts)
    table(out / "distances.csv", bins)
    table(out / "weights.csv", weights)
    gaps = {}
    for name in fit:
        means = [
            np.mean([r["fret_5"] for r in forecasts if r["id"] == name and r["method"] == m])
            for m in METHODS
        ]
        gaps[name] = cleaned(np.ptp(means))
    dump(
        out / "choice.json",
        {"r0_nm": R0, "bands": BANDS, "range": gaps, "priority": max(gaps, key=gaps.get)},
    )
    dump(out / "freeze.json", receipt(out))
    dump(
        out / "predict_cost.json",
        {
            "wall_s": time.perf_counter() - start,
            "cpu_s": time.process_time() - cpu,
            "python": platform.python_version(),
            "numpy": np.__version__,
            "scipy": scipy.__version__,
        },
    )
    return digest(out / "freeze.json")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("out", type=Path)
    print(predict(ap.parse_args().out))
