"""Estimate intervals from frozen block estimates. Compare to first-step equations."""

import csv
import json

import numpy as np

from .sample import CONFIG, digest, write_rows


def truth(spec):
    e, b, s = np.asarray(spec["exit"]), np.asarray(spec["b"]), spec["switch"]
    qmat = np.diag(1.0 - e - s) + np.array([[0, s], [s, 0]])
    q = np.linalg.solve(np.eye(2) - qmat, e * b)
    t = np.linalg.solve(np.eye(2) - qmat, np.ones(2))
    if spec["cap"] is not None:
        return q - np.linalg.matrix_power(qmat, spec["cap"]) @ q, None
    return q, t


def classify(u_lo, u_hi, log_lo, log_hi):
    gap = CONFIG["min_probability_gap_squared"]
    limit = np.log(CONFIG["min_time_ratio"])
    if u_lo > gap:
        direction = True
    elif u_hi <= gap:
        direction = False
    else:
        return "inconclusive"
    if log_hi < -limit or log_lo > limit:
        clock = True
    elif log_lo >= -limit and log_hi <= limit:
        clock = False
    else:
        return "inconclusive"
    return {
        (True, True): "both",
        (True, False): "direction",
        (False, True): "clock",
        (False, False): "neither",
    }[direction, clock]


def analyze(case_id, spec, rows):
    n = CONFIG["blocks"]
    if [int(r["block"]) for r in rows] != list(range(n)):
        raise ValueError("missing or duplicate blocks")

    def values(name):
        return np.array([float(r[name]) for r in rows])

    if (values("n") != CONFIG["launch_pairs_per_block"]).any():
        raise ValueError("unequal block sizes")
    unknown = [int(values(f"unknown{j}").sum()) for j in (0, 1)]
    obs = np.array([values(f"observed_B{j}").mean() for j in (0, 1)])
    row = dict(
        case=spec["case"],
        n_per_side=n * int(rows[0]["n"]),
        unresolved0=unknown[0],
        unresolved1=unknown[1],
        observed_B0=obs[0],
        observed_B1=obs[1],
        mixture_B=None,
        mixture_ticks=None,
        t0=None,
        t1=None,
        U=None,
        U_low=None,
        U_high=None,
        naive_squared=None,
        time_ratio=None,
        ratio_low=None,
        ratio_high=None,
        decision="unknown",
    )
    if not any(unknown):
        draws = CONFIG["bootstrap_draws"]
        rng = np.random.default_rng([CONFIG["seed"], 500, case_id])
        # One common draw of block multiplicities for U and both mean times.
        weights = rng.multinomial(n, np.full(n, 1 / n), size=draws) / n
        u, t0, t1 = (values(key) for key in ("U", "t0", "t1"))
        comparisons = 2 * sum(c["cap"] is None for c in CONFIG["cases"])
        p = CONFIG["family_alpha"] / (2 * comparisons)
        low, high = np.quantile(weights @ u, [p, 1 - p])
        lt, ht = np.quantile(np.log((weights @ t1) / (weights @ t0)), [p, 1 - p])
        row.update(
            mixture_B=obs.mean(),
            mixture_ticks=(t0.mean() + t1.mean()) / 2,
            t0=t0.mean(),
            t1=t1.mean(),
            U=u.mean(),
            U_low=low,
            U_high=high,
            naive_squared=values("naive_squared").mean(),
            time_ratio=t1.mean() / t0.mean(),
            ratio_low=np.exp(lt),
            ratio_high=np.exp(ht),
            decision=classify(low, high, lt, ht),
        )
    # Evaluate only after estimating the decision from data.
    q, t = truth(spec)
    tol = CONFIG["abs_estimate_tolerance"]
    err = np.abs(obs - q).max()
    passed = row["decision"] == spec["expected"] and err <= tol["q"]
    row.update(
        B0_exact=q[0],
        B1_exact=q[1],
        max_B_error=err,
        U_exact=None,
        t0_exact=None,
        t1_exact=None,
        U_abs_error=None,
        time_max_relative_error=None,
    )
    if t is not None:
        u0 = (q[1] - q[0]) ** 2
        row.update(t0_exact=t[0], t1_exact=t[1], U_exact=u0)
        if any(unknown):
            passed = False
        else:
            eu = abs(u0 - row["U"])
            et = np.max(np.abs(np.array([row["t0"], row["t1"]]) / t - 1))
            row.update(U_abs_error=eu, time_max_relative_error=et)
            passed &= eu <= tol["U"] and et <= tol["time_relative"]
    row["passed"] = bool(passed)
    return row


def score(out, dest):
    frozen = json.loads((out / "frozen.json").read_text())
    if frozen["paired.csv"] != digest(out / "paired.csv"):
        raise ValueError("paired predictions changed")
    with (out / "paired.csv").open() as f:
        rows = list(csv.DictReader(f))
    if len(rows) != CONFIG["blocks"] * len(CONFIG["cases"]):
        raise ValueError("unexpected number of blocks")
    summary = [
        analyze(i, s, [r for r in rows if r["case"] == s["case"]])
        for i, s in enumerate(CONFIG["cases"])
    ]
    write_rows(dest / "validation.csv", summary)
    return summary
