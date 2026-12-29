"""Freeze three deterministic two-state ensembles using the 2D acquisition only."""

import csv
import hashlib
import json
import math
import platform
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
HSQC = HERE / "sources/hsqc.csv"
TRAIN_SHA256 = "817e58fd06e3f3205f5a21d58dfde11d6230b046446dfff4425898a6ba62c499"
TEMPS = (283, 288, 293, 298, 303)
N = 256
ARMS = ("free", "guided", "reweighted")
R = 8.31446261815324 / 4184
PROTOCOL = {
    "organism": "Saccharomyces cerevisiae",
    "protein": "Yfh1",
    "isotope": "15N",
    "protein_approx_mM": 0.5,
    "temperature_K": list(TEMPS),
    "pressure_bar": 1,
    "pH": 7,
    "HEPES_mM": 20,
    "DTT_mM": 2,
    "D2O_percent": 5,
    "additional_salt": False,
    "independent_preparation": False,
    "valid_population": False,
    "valid_time": False,
}


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read(path):
    with path.open() as handle:
        rows = list(csv.DictReader(handle))
    if tuple(int(r["K"]) for r in rows) != TEMPS:
        raise ValueError("Unexpected temperature panel")
    return rows


def write(path, rows):
    with path.open("x", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=rows[0].keys(), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def dump(path, record):
    with path.open("x") as handle:
        json.dump(record, handle, indent=2, sort_keys=True, allow_nan=False)
        handle.write("\n")


def prior(k, dg, spread):
    """Exclude the current temperature, including its spread, when calculating the prior."""
    u = (np.asarray(TEMPS) - 293) / 10
    design = np.stack([np.ones(5), u, u**2], axis=1)
    take = np.arange(5) != k
    x = design[take] / spread[take, None]
    y = dg[take] / spread[take]
    leverage = np.linalg.solve(x.T @ x, design[k])
    return float(leverage @ x.T @ y), float(design[k] @ leverage)


def quantile_count(p):
    """Use the same 256 midpoint quantiles at every temperature for both generators."""
    return int(np.count_nonzero((np.arange(N) + 0.5) / N < p))


def project(n, lo, hi):
    """Closest feasible folded weight in KL divergence on the original support."""
    if not 0 <= lo <= hi <= 1 or not 0 <= n <= N:
        raise ValueError("Invalid constraints")
    if (n == 0 and lo > 0) or (n == N and hi < 1):
        raise ValueError("Observed band excludes the entire support")
    return min(max(n / N, lo), hi)


def make_predictions(dg, spread):
    if (
        dg.shape != (5,)
        or spread.shape != (5,)
        or not (np.isfinite([dg, spread]).all() and (spread > 0).all())
    ):
        raise ValueError("Expected five finite values and positive spreads")
    records = []
    for k, temp in enumerate(TEMPS):

        def folded(value, t=temp):
            return 1 / (1 + math.exp(-float(value) / (R * t)))

        estimate, var = prior(k, dg, spread)
        updated = estimate + var / (var + spread[k] ** 2) * (dg[k] - estimate)
        center, lo, hi = (folded(dg[k] + m * spread[k]) for m in (0, -1, 1))
        n = quantile_count(folded(estimate))
        guided = quantile_count(folded(updated))
        records.append(
            {
                "K": temp,
                "prior_K": " ".join(str(i) for i in TEMPS if i != temp),
                "prior_dG": round(estimate, 12),
                "prior_variance": round(var, 12),
                "guided_dG": round(float(updated), 12),
                "hsqc_folded": center,
                "lo": lo,
                "hi": hi,
                "free_n": n,
                "guided_n": guided,
                "free": n / N,
                "guided": guided / N,
                "reweighted": project(n, lo, hi),
            }
        )
    return records


def freeze(out):
    start, cpu = time.perf_counter(), time.process_time()
    if digest(HSQC) != TRAIN_SHA256:
        raise ValueError("Changed HSQC input")
    table = read(HSQC)
    dg = np.array([float(r["dG_kcal_per_mol"]) for r in table])
    spread = np.array([float(r["spread_kcal_per_mol"]) for r in table])
    rows = make_predictions(dg, spread)
    prof = np.array([[row[arm] for arm in ARMS] for row in rows])
    gap = np.ptp(prof / prof.mean(axis=0), axis=1)
    out.mkdir(parents=True, exist_ok=False)
    write(out / "predictions.csv", rows)
    dump(
        out / "lock.json",
        {
            "protocol": PROTOCOL,
            "generator": digest(Path(__file__)),
            "hsqc": TRAIN_SHA256,
            "predictions": digest(out / "predictions.csv"),
            "n": N,
            "arms": list(ARMS),
            "largest_predicted_separation_K": TEMPS[int(gap.argmax())],
            "largest_predicted_separation": float(gap.max()),
            "python": platform.python_version(),
            "numpy": np.__version__,
            "wall_seconds": time.perf_counter() - start,
            "cpu_seconds": time.process_time() - cpu,
        },
    )
    return digest(out / "lock.json")


if __name__ == "__main__":
    print(freeze(Path(sys.argv[1])))
