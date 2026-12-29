"""A1 deterministic controls. Discrete toy clocks use ticks. Archive clocks use ps."""

import csv
import json
from dataclasses import dataclass, replace
from itertools import product
from pathlib import Path

import numpy as np

from molecular_dynamics.database.frontier.generation import metrics
from molecular_dynamics.database.frontier.sampling.replay import TEMPS, read_all

LAGS = (1, 4, 16)
SEED = 20261229
TOL = 1e-12  # algebraic identities only, never a threshold for judging a physical model


@dataclass(frozen=True)
class Law:
    population: np.ndarray
    transitions: np.ndarray | None = None  # lag, observed start, observed end
    survival: np.ndarray | None = None  # P(first exit > lag | just entered A)
    mfpt: float | None = None  # mean time from equilibrium in A to the last observed state


def exact(kernel, stationary, labels):
    """Project the full process *after* propagating it, retaining hidden memory."""
    p, pi = np.asarray(kernel), np.asarray(stationary)
    labels = np.asarray(labels)
    indicator = np.eye(labels.max() + 1)[labels]
    pop = pi @ indicator
    if (p < 0).any() or (pi < 0).any() or not (pop > 0).all():
        raise ValueError("Invalid transition or state probability")
    np.testing.assert_allclose(pi.sum(), 1, rtol=0, atol=TOL)
    np.testing.assert_allclose(p.sum(axis=1), 1, rtol=0, atol=TOL)
    np.testing.assert_allclose(pi @ p, pi, rtol=0, atol=TOL)
    conditional = (indicator * pi[:, None]).T / pop[:, None]
    future = [conditional @ np.linalg.matrix_power(p, lag) @ indicator for lag in LAGS]

    # Flux across the boundary determines the entry distribution. Conditioning
    # only on current occupancy would over-represent the long visits.
    a = labels == 0
    entering = pi[~a] @ p[np.ix_(~a, a)]
    if entering.sum() <= 0:
        raise ValueError("No entry law for observed state A")
    within = p[np.ix_(a, a)]
    survival = [
        (entering @ np.linalg.matrix_power(within, lag)).sum() / entering.sum() for lag in LAGS
    ]
    transient = labels != labels.max()
    q = p[np.ix_(transient, transient)]
    hitting = np.linalg.solve(np.eye(len(q)) - q, np.ones(len(q)))
    mean_time = float(conditional[0, transient] @ hitting)
    return Law(pop, np.array(future), np.array(survival), mean_time)


def models():
    yield "double_well", np.array([[0.98, 0.02], [0.08, 0.92]]), np.array([0.8, 0.2]), [0, 1]
    three = np.array([[0.97, 0.03, 0], [0.06, 0.92, 0.02], [0, 0.08, 0.92]])
    yield "hidden_third", three, np.array([8, 4, 1]) / 13, [0, 1, 2]
    # The unobserved mode changes with probability .002 per tick. Both modes
    # have the same visible equilibrium, but their escape probabilities differ.
    slow = np.array([[0.995, 0.005], [0.02, 0.98]])
    fast = np.array([[0.9, 0.1], [0.4, 0.6]])
    mixed = np.block([[0.998 * slow, 0.002 * slow], [0.002 * fast, 0.998 * fast]])
    yield "slow_projection", mixed, np.array([0.4, 0.1, 0.4, 0.1]), [0, 1, 0, 1]


def controls(name, p, pi, labels, truth):
    """Each variant declares expected population and time decisions separately."""
    pop = truth.population
    n = len(pop)
    visible = np.arange(n)
    relabel = exact(p[::-1, ::-1], pi[::-1], labels[::-1])
    yield "relabel_microstates", relabel, True, True
    yield "uniform_weights", replace(truth, population=np.full(n, 1 / n)), False, True
    yield "wrong_clock", exact(p @ p, pi, labels), True, False
    iid = exact(np.tile(pop, (n, 1)), pop, visible)
    yield "independent_frames", iid, True, False
    if name == "slow_projection":
        yield "memoryless", exact(truth.transitions[0], pop, visible), True, False
    if name == "hidden_third":
        # Retain the conditional law of A/B and leave the unseen C clock unknown.
        restricted = np.append(pop[:2] / pop[:2].sum(), 0.0)
        yield "omit_third", Law(restricted), False, None


def synthetic():
    for name, p, pi, labels in models():
        ref = exact(p, pi, labels)
        for method, pred, want_pop, want_time in controls(name, p, pi, labels, ref):
            tv = float(np.abs(pred.population - ref.population).sum() / 2)
            lag_tv = [None] * len(LAGS)
            survival_error = log_error = time_ok = None
            if pred.mfpt is not None:
                lag_tv = np.abs(pred.transitions - ref.transitions).sum(axis=2).max(axis=1) / 2
                survival_error = float(np.abs(pred.survival - ref.survival).max())
                log_error = float(abs(np.log(pred.mfpt / ref.mfpt)))
                time_ok = bool(max(*lag_tv, survival_error, log_error) <= TOL)
            yield dict(
                model=name,
                control=method,
                truth_pi=json.dumps(ref.population.tolist()),
                predicted_pi=json.dumps(pred.population.tolist()),
                population_tv=tv,
                rare_abs=abs(pred.population[-1] - ref.population[-1]),
                **{f"lag_{lag}_worst_tv": e for lag, e in zip(LAGS, lag_tv, strict=True)},
                survival_max_abs=survival_error,
                truth_mfpt_ticks=ref.mfpt,
                predicted_mfpt_ticks=pred.mfpt,
                mfpt_abs_log_error=log_error,
                population_match=tv <= TOL,
                time_match=time_ok,
                expected_population_match=want_pop,
                expected_time_match=want_time,
                passed=((tv <= TOL) == want_pop and time_ok == want_time),
            )


def archives():
    """Reuse both archives' original pair and frame conventions."""
    data = read_all()
    if len(data) != 5:
        raise ValueError("Expected five mdCATH domains")
    for domain, (ref, _, series) in data.items():
        for temp, replicas in zip(TEMPS, series, strict=True):
            if replicas.shape[:2] != (5, 400):
                raise ValueError("Missing mdCATH replicas or frames")
            yield domain, temp, "production", 1000, ref / 10, range(5), replicas

    # Villin uses velocities initialized at 300 K, without a thermostat.
    with np.load(metrics.STOCK / "ns_stock_101.frames.npz") as z:
        ref = metrics._distances(metrics._chain(z["x"][:1]))[0]
    ids, contacts = [], []
    for seed, frames in metrics._stock():
        ids.append(seed)
        contacts.append(metrics._distances(metrics._chain(frames)) < 0.8)
    yield "Villin", 300, "initial_velocity", 50, ref, ids, np.array(contacts)


def paired_interval(values):
    """Enumerate n**n bootstrap samples of whole replica differences (n = 2 or 5)."""
    n = len(values)
    if n not in (2, 5):
        raise ValueError("Exact bootstrap expects two or five replicas")
    index = np.array(list(product(range(n), repeat=n)))
    means = np.asarray(values)[index].mean(axis=1)
    return np.quantile(means, [0.025, 0.975], method="inverted_cdf")


def contact_control(x, y):
    """Compare the same finite frames. Permuting all pairs together preserves counts."""
    if x.shape != y.shape or x.ndim != 2 or len(x) < 3 or not x.shape[1]:
        raise ValueError("Expected matching contact series with at least three frames")
    n = len(x)
    counts = x.sum(axis=0, dtype=float)
    expected = (2 * counts * (n - counts) / (n * (n - 1))).mean()
    same = np.array_equal(counts, y.sum(axis=0))
    original = np.mean(x[1:] != x[:-1])
    shuffled = np.mean(y[1:] != y[:-1])
    repeat = np.abs(counts / n - x[0]).mean()
    # Downsample both phases and compare counts at the same elapsed time.
    parity = [x[::2], x[1::2]]
    split = sum((z[1:] != z[:-1]).sum(axis=0) for z in parity)
    stride_ok = np.array_equal(split, (x[2:] != x[:-2]).sum(axis=0))
    return dict(
        original_pct=100 * original,
        shuffled_pct=100 * shuffled,
        expected_shuffle_pct=100 * expected,
        delta_pp=100 * (shuffled - original),
        repeat_first_occ_mae_pp=100 * repeat,
        same_counts=same,
        stride_ok=stride_ok,
        shuffle_rejected=bool(shuffled > original),
        repeat_rejected=bool(repeat > 0 and original > 0),
    )


def replay():
    rng = np.random.default_rng(SEED)
    details, summary = [], []
    for domain, temp, role, dt, ref, ids, replicas in archives():
        shuffled = np.array([x[rng.permutation(len(x))] for x in replicas])
        for group, mask in (("native", ref < 0.8), ("near", (ref >= 0.8) & (ref < 0.95))):
            if not mask.any():
                raise ValueError(f"Empty {group} pair set for {domain}")
            info = dict(
                domain=domain,
                temperature_K=temp,
                temperature_role=role,
                interval_ps=dt,
                group=group,
                pairs=mask.sum(),
                frames=replicas.shape[1],
            )
            rows = []
            for seed, x, y in zip(ids, replicas, shuffled, strict=True):
                scores = contact_control(x[:, mask], y[:, mask])
                rows.append(scores)
                details.append(dict(**info, replica=seed, **scores))
            lo, hi = paired_interval([r["delta_pp"] for r in rows])
            fields = (
                "original_pct",
                "shuffled_pct",
                "expected_shuffle_pct",
                "delta_pp",
                "repeat_first_occ_mae_pp",
            )
            checks = ("same_counts", "stride_ok", "shuffle_rejected", "repeat_rejected")
            flags = {k: all(row[k] for row in rows) for k in checks}
            summary.append(
                dict(
                    **info,
                    replicas=len(rows),
                    **{k: np.mean([row[k] for row in rows]) for k in fields},
                    delta_pp_lo95=lo,
                    delta_pp_hi95=hi,
                    evidence="insufficient_n2" if len(rows) == 2 else "descriptive_only",
                    **flags,
                    passed=all(flags.values()),
                )
            )
    return details, summary


def run(out: Path):
    out.mkdir(parents=True, exist_ok=True)
    analytic = list(synthetic())
    details, summary = replay()
    for name, rows in (("synthetic", analytic), ("replicas", details), ("replay", summary)):
        with (out / f"{name}.csv").open("w", newline="", encoding="utf-8") as f:
            writer = csv.DictWriter(f, fieldnames=rows[0], lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
    return {
        "synthetic_cases": len(analytic),
        "synthetic_passed": sum(row["passed"] for row in analytic),
        "replay_groups": len(summary),
        "replay_passed": sum(row["passed"] for row in summary),
        "passed": all(row["passed"] for row in analytic + summary),
    }
