"""Exact killed-chain draws with integer-valued, unequal step completion times."""

from time import perf_counter, process_time

import numpy as np

from e3.v1.run import BURN, diagnostic
from study import BASE, bootstrap, read, write

EXTRA = [BASE / "e3/v1/run.py"]
P = np.array([0.02, 1 / 150])
Q = [0.0, 0.02, 0.10, 0.20, 0.35]
N, R = 16384, 12
LIMITS = dict(ks=0.02, tail=0.02, right=0.02, mean=0.05)


def law(q):
    kernel = (1 - P[:, None]) * np.array([[1 - q, q], [q, 1 - q]])
    survive = np.linalg.matrix_power(kernel, BURN)
    eig, v = np.linalg.eig(kernel)
    m = (v * eig[None, :] ** np.arange(6000)[:, None, None]) @ np.linalg.inv(v)
    joint = m @ (P[:, None] * np.array([[0.9, 0.1], [0.1, 0.9]]))
    cdf = joint.mean(axis=1).sum(1).cumsum()
    assert abs(cdf[-1] - 1) < 1e-12
    exit_cdf = joint.transpose(1, 0, 2).reshape(2, -1).cumsum(1)
    exit_cdf[:, -1] = 1.0
    return (
        survive,
        exit_cdf,
        cdf,
        joint[:, :, 1].sum(0).mean(),
        np.linalg.solve(np.eye(2) - kernel, np.ones(2)).mean(),
    )


def exits(start, table, rng):
    u = rng.random(start.shape)
    z = np.empty_like(start)
    for s in (0, 1):
        mask = start == s
        z[mask] = np.searchsorted(table[s], u[mask])
    return z // 2 + 1, z % 2


def schedule(times, side, intervals):
    # Integer completion times. At a tie the smaller replica index is processed first.
    finish = times * intervals
    winner = finish.argmin(1)
    i = np.arange(len(winner))
    stop = finish[i, winner, None]
    completed = (stop - (np.arange(times.shape[1]) > winner[:, None])) // intervals
    assert (completed <= times).all() and ((completed == times).sum(1) == 1).all()
    return completed.sum(1), side[i, winner], stop[:, 0]


def simulate(law_data, k, rng):
    survive, table = law_data[:2]
    time, side = exits(rng.integers(2, size=N), table, rng)
    if k == 1:
        yield "serial", time, side, 0.0, time.mean(), time.mean()
        return
    active = time > BURN
    n = int(active.sum())
    # Independent uniform starts, forced to survive BURN by restarting failures.
    attempts = np.zeros((n, k), int)
    start = np.empty_like(attempts)
    pending = np.ones_like(start, bool)
    while pending.any():
        s = rng.integers(2, size=pending.sum())
        t, _ = exits(s, table, rng)
        attempts[pending] += np.minimum(t, BURN)
        start[pending] = rng.random(len(s)) < survive[s, 1] / survive[s].sum(1)
        pending[pending] = t <= BURN
    times, sides = exits(start, table, rng)
    elapsed = np.minimum(time, BURN)
    speed = np.arange(1, k + 1)
    for arm, interval in [("async", speed), ("outcome_dependent", speed * (2 - sides))]:
        steps, exit_side, wall = schedule(times, sides, interval)
        total = elapsed.copy()
        total[active] += steps
        right = side.copy()
        right[active] = exit_side
        ticks = elapsed.copy()
        ticks[active] += (attempts * speed).max(1) + wall
        work = total.mean() + attempts.sum() / N
        yield arm, total, right, attempts.sum() / N, work, ticks.mean()


def predict(out):
    diagnostics = []
    rows = []
    for index, q in enumerate(Q):
        tv, gap = diagnostic(P, q)
        diagnostics.append(dict(q=q, tv=tv, gap=gap, open=int(max(tv, gap) < 0.02)))
        table = law(q)
        for rep in range(R):
            for k in [1, 2, 4, 8]:
                seed = 201023 + index * 1000 + rep * 10 + k
                t, c = perf_counter(), process_time()
                runs = list(simulate(table, k, np.random.default_rng(seed)))
                wall, cpu = perf_counter() - t, process_time() - c
                for arm, h, s, prep, work, ticks in runs:
                    rows.append(
                        dict(
                            q=q,
                            k=k,
                            arm=arm,
                            rep=rep,
                            seed=seed,
                            n=N,
                            wall_s=wall,
                            cpu_s=cpu,
                            shared_arms=len(runs),
                            prep=prep,
                            work=work,
                            ticks=ticks,
                            mean_steps=h.mean(),
                            p_right=s.mean(),
                            survival200=(h > 200).mean(),
                            hist=" ".join(map(str, np.bincount(h))),
                        )
                    )
    write(out / "gate.csv", diagnostics)
    write(out / "exit.csv", rows)
    return []


def score(out):
    results = []
    reference = []
    raw = read(out / "exit.csv")
    for q in Q:
        _, _, cdf, right, mean = law(q)
        reference.append(dict(q=q, mean_steps=mean, p_right=right, tail=1 - cdf[199]))
        for k in [1, 2, 4, 8]:
            for arm in ["serial"] if k == 1 else ["async", "outcome_dependent"]:
                values = []
                for r in raw:
                    if (float(r["q"]), int(r["k"]), r["arm"]) != (q, k, arm):
                        continue
                    hist = np.fromstring(r["hist"], sep=" ")
                    assert hist.sum() == N and hist[0] == 0
                    values.append(
                        [
                            abs(hist.cumsum()[1:] / N - cdf[: len(hist) - 1]).max(),
                            abs(float(r["survival200"]) - (1 - cdf[199])),
                            abs(float(r["p_right"]) - right),
                            abs(float(r["mean_steps"]) / mean - 1),
                        ]
                    )
                assert len(values) == R
                group = dict(q=q, k=k, arm=arm)
                for j, m in enumerate(LIMITS):
                    v = np.array(values)[:, j]
                    stats = bootstrap(v)
                    group.update({m + "_" + key: val for key, val in stats.items()})
                    group[m + "_upper"] = np.quantile(
                        np.random.default_rng(562).choice(v, (10000, R)).mean(1),
                        1 - 0.05 / 4,
                    )
                group["pass"] = int(
                    all(group[m + "_upper"] <= tol for m, tol in LIMITS.items())
                )
                results.append(group)
    write(out / "truth.csv", reference)
    write(out / "summary.csv", results)
    return []


def check(out):
    assert len(read(out / "exit.csv")) == len(Q) * 7 * R
    # Exhaustively compare discrete chronological order including simultaneous finishes.
    for k in [2, 4, 8]:
        times = np.array(list(__import__("itertools").product([1, 2, 3], repeat=k)))
        idx = np.arange(k)
        got = schedule(times, np.broadcast_to(idx, times.shape), idx + 1)
        for i, row in enumerate(times):
            ordered = sorted(
                (t * (j + 1), j, t == n)
                for j, n in enumerate(row)
                for t in range(1, n + 1)
            )
            expected = next(
                (l + 1, j, t) for l, (t, j, hit) in enumerate(ordered) if hit
            )
            assert tuple(x[i] for x in got) == expected
