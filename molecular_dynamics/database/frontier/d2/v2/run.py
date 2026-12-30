"""Counterfactual five-action channel experiment with common draws and a separate verifier."""

from pathlib import Path
from time import perf_counter

import numpy as np

from study import bootstrap, read, write

HERE = Path(__file__).parent
ACTIONS = ["sample", "switch", "extend", "restart", "verify"]
COST = np.array([1, 2, 3, 2, 4])
ARMS = ["fixed64", "uniform", "value", "bayes"]
# Existence, occupancy, waiting time divided by 100. Absent-state waiting is censored at 100.
TARGET = np.repeat(
    [
        [0, 0, 1],
        [0, 0, 1],
        [1, 0.04, 0.95],
        [1, 0.12, 0.6],
        [1, 0.3, 0.4],
        [1, 0.6, 0.15],
    ],
    2,
    axis=0,
)
N = 192


def truth(level):
    y = np.tile(np.arange(len(TARGET)), N // len(TARGET))
    return np.random.default_rng(901 + level).permutation(y)


def channels(level):
    exists, p, w = TARGET.T
    nuisance = (np.arange(len(TARGET)) % 2) * 0.22
    q = np.stack(
        [
            0.08 + 0.34 * exists + nuisance,
            0.13 + 0.52 * p + nuisance,
            0.08 + 0.78 * (1 - w),
            0.12 + 0.7 * p,
            0.025 + 0.91 * exists,
        ],
        axis=1,
    )
    return 0.5 + (q - 0.5) * (1 - 0.40 * level)


def update_value(post, est):
    # Each column reports the expected reduction of a weighted quadratic Bayes risk.
    p = post @ est
    cov = np.stack(
        [post @ (est * y[:, None]) - (post @ y)[:, None] * p for y in TARGET.T], axis=2
    )
    return ((cov**2) @ np.array([0.5, 0.25, 0.25])) / (p * (1 - p) * COST)


def simulate(level, policy, est, tape, confirm):
    start = perf_counter()
    post = np.full((N, len(TARGET)), 1 / len(TARGET))
    prior = update_value(post, est)
    rng = np.random.default_rng(5901 + level)
    used = np.zeros(N, int)
    counts = np.zeros((N, 5), int)
    proposals = np.full((N, 64), -1, int)
    logs = []
    for step in range(64):
        ids = np.flatnonzero(used < 64)
        if not len(ids):
            break
        allowed = used[ids, None] + COST <= 64
        value = update_value(post[ids], est)
        choice = np.zeros(len(ids), int)
        explore = np.zeros(len(ids), bool)
        if policy != "fixed64" and step >= 4:
            if policy == "uniform":
                choice = np.where(allowed, (np.arange(5) - step + 4) % 5, 9).argmin(1)
            else:
                scores = value if policy == "bayes" else prior[ids] / (1 + counts[ids])
                choice = np.where(allowed, scores, -1).argmax(1)
                explore = rng.random(len(ids)) < 0.15
                choice[explore] = np.where(
                    allowed, rng.random(allowed.shape), -1
                ).argmax(1)[explore]
        obs = tape[ids, choice, counts[ids, choice]]
        prob = (post[ids] @ est)[np.arange(len(ids)), choice]
        price = COST[choice]
        used[ids] += price
        counts[ids, choice] += 1
        proposal = choice < 2
        proposals[ids[proposal], step] = obs[proposal]
        likelihood = est[:, choice].T
        post[ids] *= np.where(obs[:, None], likelihood, 1 - likelihood)
        post[ids] /= post[ids].sum(1)[:, None]
        for i, j in enumerate(ids):
            logs.append(
                dict(
                    level=level,
                    case=j,
                    arm=policy,
                    step=step,
                    action=ACTIONS[choice[i]],
                    cost=price[i],
                    total=used[j],
                    explore=int(explore[i]),
                    prior_p=round(prob[i], 7),
                    expected_gain_per_unit=round(value[i, choice[i]], 8),
                    observed=int(obs[i]),
                )
            )
    assert (used == 64).all()
    pick = np.argsort(-proposals, axis=1, kind="stable")[:, :4]
    positives = np.take_along_axis(proposals, pick, axis=1)
    assert (positives >= 0).all()
    checks = confirm[np.arange(N)[:, None], pick, positives]
    pred = post @ TARGET
    elapsed = perf_counter() - start
    rows = [
        dict(
            level=level,
            case=j,
            arm=policy,
            selected=" ".join(map(str, pick[j])),
            verified=int(checks[j].sum()),
            present=pred[j, 0],
            occupancy=pred[j, 1],
            wait100=pred[j, 2],
            nominate=int(pred[j, 0] >= 0.9 and checks[j].sum() >= 3),
            acquisition=64,
            independent_cost=16,
            batch_cases=N,
            elapsed_s=elapsed,
        )
        for j in range(N)
    ]
    return logs, rows


def predict(out):
    inputs = [HERE / "rounds.csv", HERE.parent / "v1/replay.csv"]
    original = read(inputs[1])
    rounds = read(inputs[0])
    cost = []
    for panel in ["crystal", "replicas", "additional"]:
        for step in range(1, 5):
            group = [
                r for r in rounds if r["panel"] == panel and int(r["round"]) == step
            ]
            v = [float(r["verify_s"]) for r in group]
            cost.append(
                dict(
                    panel=panel,
                    round=step,
                    n=len(group),
                    verify_total=sum(v),
                    median_cpu=np.median(v),
                    q95=np.quantile(v, 0.95),
                )
            )
    write(out / "marginal.csv", cost)
    assert len(rounds) == 4 * len(original)
    keys = {(r["method"], r["run"], int(r["round"])): r for r in rounds}
    assert len(keys) == len(rounds)
    for r in original:
        run = "_".join(r[f] for f in ["case", "seed", "arm"])
        g = [keys[r["method"], run, i] for i in range(1, 5)]
        assert all(int(row["steps"]) == 1280 * i for i, row in enumerate(g, 1))
        assert all(
            abs(float(g[-1][k]) - float(r[k])) < 1e-8 for k in ["cpu_s", "wall_s"]
        )
        assert sum(float(row["verify_s"]) for row in g) <= float(r["cpu_s"])
    log, forecasts, dev = [], [], []
    for level in [0, 1]:
        rng = np.random.default_rng(3000 + level)
        q = channels(level)
        calibration = rng.random((len(q), 512, 5)) < q[:, None, :]
        est = (calibration.sum(1) + 1) / 514
        for i, values in enumerate(est):
            dev.append(
                dict(level=level, stratum=i, **dict(zip(ACTIONS, values, strict=True)))
            )
        # Only this simulated environment knows which test stratum generated the measurements.
        y = truth(level)
        tape = rng.random((N, 5, 64)) < q[y, :, None]
        rates = np.where(
            TARGET[y, 0, None] > 0, np.array([0.25, 0.88]), np.array([0.015, 0.065])
        )
        confirm = rng.random((N, 64, 2)) < rates[:, None, :]
        for policy in ARMS:
            actions, rows = simulate(level, policy, est, tape, confirm)
            log.extend(actions)
            forecasts.extend(rows)
    write(out / "calibration.csv", dev)
    write(out / "allocation.csv", log)
    write(out / "predictions.csv", forecasts)
    return inputs


def score(out):
    rows = []
    for r in read(out / "predictions.csv"):
        level, j = int(r["level"]), int(r["case"])
        target = TARGET[truth(level)[j]]
        diff = abs(
            np.array([float(r[k]) for k in ["present", "occupancy", "wait100"]])
            - target
        )
        rows.append(
            dict(
                level=level,
                case=j,
                arm=r["arm"],
                positive=int(target[0]),
                called=int(r["nominate"]),
                existence=diff[0],
                occupancy=diff[1],
                capped_wait=diff[2] * 100,
            )
        )
    write(out / "cases.csv", rows)
    summary = []
    for level in [0, 1]:
        for method in ARMS:
            group = [r for r in rows if r["level"] == level and r["arm"] == method]
            for metric in [
                "recall",
                "false_alarm",
                "existence",
                "occupancy",
                "capped_wait",
            ]:
                if metric in ["recall", "false_alarm"]:
                    v = [
                        r["called"]
                        for r in group
                        if r["positive"] == int(metric == "recall")
                    ]
                else:
                    v = [r[metric] for r in group]
                summary.append(
                    dict(
                        level=level, arm=method, metric=metric, n=len(v), **bootstrap(v)
                    )
                )
    write(out / "budget.csv", summary)
    shared = []
    for level in [0, 1]:
        calls = np.array(
            [
                [r["called"] for r in rows if r["level"] == level and r["arm"] == m]
                for m in ARMS
            ]
        )
        incorrect = calls != TARGET[truth(level), 0]
        for i, j in zip(*np.triu_indices(4, 1), strict=True):
            shared.append(
                dict(
                    level=level,
                    a=ARMS[i],
                    b=ARMS[j],
                    shared=np.mean(incorrect[i] & incorrect[j]),
                    independent=np.mean(incorrect[i]) * np.mean(incorrect[j]),
                )
            )
    write(out / "shared.csv", shared)
    return []


def check(out):
    from collections import Counter

    costs = Counter()
    for r in read(out / "allocation.csv"):
        k = (r["case"], r["level"], r["arm"])
        costs[k] += int(r["cost"])
        assert (
            costs[k] == int(r["total"])
            and int(r["cost"]) == COST[ACTIONS.index(r["action"])]
        )
    assert len(costs) == N * 8 and set(costs.values()) == {64}
    assert all(
        len(set(r["selected"].split())) == 4 for r in read(out / "predictions.csv")
    )
