"""Verify exported pair differences against held reference predictions, using local data."""

import csv
import sys
from pathlib import Path

import numpy as np
from export_bias import W, m2_delta

here = Path(__file__).resolve().parent
ext = here.parents[2] / "evaluations/2026-12-25/alkali_external"
sys.path.insert(0, str(ext))
import evaluate as e  # noqa: E402


def main():
    rows = {r["observation_id"]: r for r in e.held}
    residuals = []
    with (ext / "comparisons.csv").open() as f:
        for r in csv.DictReader(f):
            if r["run"] != "main":
                continue
            a, b = [rows[r[k]]["construct_id"] for k in ("obs_a", "obs_b")]
            s, t = e.chain(a), e.chain(b)
            (i,) = [j for j, (x, y) in enumerate(zip(s, t, strict=True)) if x != y]
            m = m2_delta(t, i, s[i])
            z = (np.array(e.features[a][0], float) - np.array(e.features[b][0], float)) @ W["esm"]
            residuals.append([abs(m - float(r["M2_gap_pp"])), abs(z - float(r["M3_gap_pp"]))])
    errors = np.asarray(residuals)
    print(errors.shape, "max absolute residuals (pp)", errors.max(axis=0))
    if errors.shape != (66, 2) or not np.all(errors < 1e-6):
        raise ValueError("deployment score mismatch")


if __name__ == "__main__":
    main()
