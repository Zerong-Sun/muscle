"""Post-hoc checks with no influence on method selection or frozen gates."""

import csv
from pathlib import Path

import analyze as a
import engine as e
import numpy as np


def moments(h, ticks=e.LENGTH):
    """Propagate state-resolved raw moments of cumulative arrivals, without sampling."""
    q, b, alpha, dt, _ = e.model(h)
    k, m, _, j = e.solve(q, b, alpha)
    p = alpha @ np.linalg.matrix_power(k, e.BURN)
    first = np.zeros(e.S)
    second = np.zeros(e.S)
    reinject = np.outer(b, alpha)
    for _ in range(ticks):
        second = second @ k + (2 * first + p) @ reinject
        first = first @ k + p @ reinject
        p = p @ k
    count = first.sum()
    variance = second.sum() - count**2
    wrong = np.zeros(e.S)
    wrong[6] = 1.0
    return count, variance, j * ticks, (wrong @ m) / (alpha @ m) - 1


def results():
    checks = []
    for h in e.HEIGHTS:
        mean, var, ref, shift = moments(h)
        for n, slots in ((1, 96), (2, 576)):
            if h == 0 and n > 1:
                continue
            root = a.BASE / f"C2-00{n}" / "analysis/summary.csv"
            rows = a.read(root)
            direct = next(r for r in rows if int(r["height"]) == h and r["method"] == "direct")
            exact = var / (ref * ref * slots) + (mean / ref - 1) ** 2
            candidate = "stratified" if n == 2 else "pilot"
            alternative = next(
                r for r in rows if int(r["height"]) == h and r["method"] == candidate
            )
            checks.append(
                dict(
                    experiment=n,
                    height=h,
                    slots=slots,
                    hits_per_slot=mean,
                    relative_flux=mean / ref,
                    exact_direct_mse=exact,
                    observed_direct_mse=float(direct["relative_mse"]),
                    candidate=candidate,
                    exact_over_candidate=exact / float(alternative["relative_mse"]),
                    delta6_mfpt_relative_change=shift,
                )
            )
    return checks


if __name__ == "__main__":
    rows = results()
    with Path(__file__).with_suffix(".csv").open("x", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
