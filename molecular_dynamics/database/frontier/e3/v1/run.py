"""Discrete-time replica exit experiment. Draw geometric times instead of stepping."""

from time import perf_counter, process_time

import numpy as np
from study import bootstrap, read, write

N = 32768
R = 16
BURN = 8
MODELS = {"mix": (np.array([0.01, 0.01]), 0.35), "locked": (np.array([0.02, 1 / 150]), 0.0)}


def propagate(s, n, q, rng):
    return s ^ (rng.random(s.shape) < (1 - (1 - 2 * q) ** n) / 2)


def diagnostic(p, q):
    m = np.array([[1 - q, q], [q, 1 - q]])
    kernel = (1 - p[:, None]) * m
    survive = np.linalg.matrix_power(kernel, BURN)
    cond = survive / survive.sum(1)[:, None]
    right = cond @ np.linalg.solve(np.eye(2) - kernel, p * [0.1, 0.9])
    return abs(cond[0, 0] - cond[1, 0]), abs(right[1] - right[0])


def simulate(p, q, k, rng):
    entry = rng.integers(2, size=N)
    time = rng.geometric(p[entry])
    state = propagate(entry, time - 1, q, rng)
    prep = np.zeros(N, int)
    retries = 0
    work = time.copy()
    depth = time.copy()
    corr = 0
    if k > 1:
        active = time > BURN
        n = sum(active)
        corr = np.minimum(time, BURN).mean()
        # Independent attempts start uniformly. Discard a failed dephasing
        # attempt, but debit its actual length and retain reference exits.
        start = np.empty((n, k), int)
        spent = np.zeros_like(start)
        pending = np.ones_like(start, bool)
        while pending.any():
            s = rng.integers(2, size=pending.sum())
            t = rng.geometric(p[s])
            spent[pending] += np.minimum(t, BURN)
            start[pending] = propagate(s, BURN, q, rng)
            pending[pending] = t <= BURN
            retries += pending.sum()
        times = rng.geometric(p[start])
        winner = times.argmin(1)
        idx = np.arange(n)
        first = times[idx, winner]
        state[active] = propagate(start[idx, winner], first - 1, q, rng)
        time[active] = BURN + k * (first - 1) + winner + 1
        prep[active] = spent.sum(1)
        work[active] = BURN + prep[active] + k * first
        depth[active] = BURN + spent.max(1) + first
    right = rng.random(N) < (0.1 + 0.8 * state)
    return dict(
        mean_steps=time.mean(),
        tail200=(time > 200).mean(),
        right=right.mean(),
        corr_steps=corr,
        prep_steps=prep.mean(),
        retries=retries,
        work_steps=work.mean(),
        depth_steps=depth.mean(),
        per_entry_right=" ".join(str(right[entry == i].mean()) for i in range(2)),
        hist=" ".join(map(str, np.bincount(time))),
    )


def predict(out):
    rows = []
    diagnostics = []
    for i, (model, (p, q)) in enumerate(MODELS.items()):
        tv, gap = diagnostic(p, q)
        diagnostics.append(
            dict(model=model, conditional_tv=tv, exit_gap=gap, allowed=int(max(tv, gap) < 0.02))
        )
        for rep in range(R):
            for k in np.roll([1, 2, 4, 8], rep % 4):
                seed = 70100 + i * 10000 + rep * 100 + int(k)
                t, c = perf_counter(), process_time()
                values = simulate(p, q, k, np.random.default_rng(seed))
                rows.append(
                    dict(
                        model=model,
                        rep=rep,
                        k=k,
                        n=N,
                        seed=seed,
                        wall_s=perf_counter() - t,
                        cpu_s=process_time() - c,
                        **values,
                    )
                )
    write(out / "diagnostics.csv", diagnostics)
    write(out / "exit.csv", rows)
    return []


def score(out):
    detail = []
    for r in read(out / "exit.csv"):
        p, _ = MODELS[r["model"]]
        h = np.fromstring(r["hist"], sep=" ")
        assert sum(h) == N and h[0] == 0
        cdf = 1 - ((1 - p) ** np.arange(len(h))[:, None]).mean(1)
        detail.append(
            dict(
                model=r["model"],
                k=int(r["k"]),
                rep=r["rep"],
                ks=abs(h.cumsum() / N - cdf).max(),
                tail_error=abs(float(r["tail200"]) - np.mean((1 - p) ** 200)),
                right_error=abs(float(r["right"]) - 0.5),
                relative_mean=abs(float(r["mean_steps"]) / 100 - 1),
                **{
                    key: float(r[key])
                    for key in [
                        "mean_steps",
                        "tail200",
                        "right",
                        "prep_steps",
                        "work_steps",
                        "depth_steps",
                        "cpu_s",
                        "wall_s",
                    ]
                },
            )
        )
    write(out / "errors.csv", detail)
    results = []
    for model in MODELS:
        for k in [1, 2, 4, 8]:
            for metric in list(detail[0])[3:]:
                v = [r[metric] for r in detail if r["model"] == model and r["k"] == k]
                assert len(v) == R
                u = np.random.default_rng(562).choice(v, (10000, R)).mean(1)
                results.append(
                    dict(
                        model=model,
                        k=k,
                        metric=metric,
                        **bootstrap(v),
                        upper4=np.quantile(u, 1 - 0.05 / 4),
                    )
                )
    write(out / "summary.csv", results)
    return []
