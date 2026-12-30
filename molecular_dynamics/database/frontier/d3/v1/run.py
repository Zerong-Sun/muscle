"""Distance-bin contact predictions and a separate two-state acquisition control."""

from time import perf_counter

import numpy as np
from study import BASE, bootstrap, read, write

TRAIN = BASE / "d1/v1/runs/2026-12-29-D1-001"
TEST = BASE / "d1/v2/transfer/runs/2026-12-29-D1-E02"
ARMS = ["random", "breadth", "repeat", "corrected", "disagree", "student"]
BUDGET = [12, 24, 36, 46]


def pairs(a):
    i, j = np.triu_indices(len(a), 4)
    d = np.linalg.norm(a[i] - a[j], axis=1)
    k = (d >= 0.65) & (d < 0.95)
    return i[k], j[k], np.floor((d[k] - 0.65) * 100).astype(int)


def obs(a, x):
    i, j, b = pairs(a)
    y = (np.linalg.norm(x[:, i] - x[:, j], axis=-1) < 0.8).mean(0)
    return b, y


def fit(data, selected):
    b, y = map(np.concatenate, zip(*(data[k] for k in selected), strict=True))
    return (np.bincount(b, y, minlength=30) + 1) / (np.bincount(b, minlength=30) + 2)


def purchase(data, cost, method, seed, cap):
    rng = np.random.default_rng(seed)
    domains = sorted({d for d, _ in cost})
    rng.shuffle(domains)
    order = [
        (d, op)
        for op in ["plain", "fixed_b" if method == "corrected" else "plain_b"]
        for d in domains
    ]
    if method == "random":
        rng.shuffle(order)
    if method == "repeat":
        order.sort(key=lambda k: domains.index(k[0]))
    selected = []
    while order:
        if method == "disagree" and len(selected) > 1:
            mean = fit(data, selected)

            def priority(k, selected=selected, mean=mean):
                first = (k[0], "plain")
                if first not in selected:
                    return int(k == first) * 0.04
                b, y = data[first]
                return np.mean((y - mean[b]) ** 2) / cost[k]

            order.sort(key=priority, reverse=True)
        key = order.pop(0)
        if cost[key] <= cap:
            cap -= cost[key]
            selected.append(key)
    return selected


def rates(x):
    return np.stack([0.035 + 0.022 * x, 0.14 - 0.06 * x], axis=-1)


def synthetic():
    rows = []
    for seed in range(32):
        for method, n, m, t in [
            ("base", 4, 8, 64),
            ("families", 16, 2, 64),
            ("entrances", 4, 8, 64),
            ("independent", 4, 32, 16),
            ("long", 4, 1, 512),
            ("drop_no_exit", 4, 8, 64),
        ]:
            start = perf_counter()
            rng = np.random.default_rng(800 + seed)
            x = np.repeat(np.linspace(-1, 1, n), m)
            p = rates(x)
            s = np.zeros(len(x), int)
            if method == "entrances":
                s[1::2] = 1
            total = np.zeros((len(x), 2))
            change = np.zeros_like(total)
            idx = np.arange(len(x))
            for _ in range(t):
                jump = rng.random(len(x)) < p[idx, s]
                total[idx, s] += 1
                change[idx, s] += jump
                s ^= jump.astype(int)
            keep = change.sum(1) > 0 if method == "drop_no_exit" else np.ones(len(x), bool)
            X = np.stack([np.ones_like(x), x], axis=1)[keep]
            for state in range(2):
                w = total[keep, state]
                coef = np.linalg.solve((X.T * w) @ X + 1e-8 * np.eye(2), X.T @ change[keep, state])
                rows.append(
                    dict(
                        seed=seed,
                        arm=method,
                        steps=len(x) * t,
                        segments=len(x),
                        kept=sum(keep),
                        state=state,
                        intercept=coef[0],
                        slope=coef[1],
                        events=change[keep, state].sum(),
                        elapsed_s=perf_counter() - start,
                    )
                )
    return rows


def predict(out):
    files = [TRAIN / "panel.npz", TRAIN / "acquisition.csv"]
    z = np.load(files[0])
    cost = {
        (r["domain"], r["op"]): float(r["wall_s"])
        for r in read(files[1])
        if r["op"] in ("plain", "plain_b", "fixed_b")
    }
    data = {(d, o): obs(z[d + "_A"], z[d + "_" + o]) for d, o in cost}
    assert len(data) == 15
    rows = []
    for seed in range(16):
        for cap in BUDGET:
            for arm in ARMS:
                start = perf_counter()
                selected = purchase(data, cost, arm, seed, cap)
                p = fit(data, selected)
                if arm == "student":
                    p = p.reshape(10, 3).mean(1)
                rows.append(
                    dict(
                        arm=arm,
                        seed=seed,
                        cap=cap,
                        charged_s=sum(cost[k] for k in selected),
                        batches=len(selected),
                        domains=len(set(d for d, _ in selected)),
                        selection=" ".join("/".join(k) for k in selected),
                        fit_s=perf_counter() - start,
                        bins=len(p),
                        prob=" ".join(map(str, p)),
                    )
                )
    write(out / "models.csv", rows)
    write(out / "chains.csv", synthetic())
    return files


def score(out):
    files = [TEST / "input/prepared.npz"]
    a = np.load(files[0])
    rows = []
    for d in a.files:
        for rep in [1, 2]:
            files.append(TEST / d / f"320_{rep}.npz")
            b, y = obs(a[d], np.load(files[-1])["xyz"])
            for r in read(out / "models.csv"):
                p = np.fromstring(r["prob"], sep=" ")[b // (30 // int(r["bins"]))]
                rare = (y > 0) & (y <= 0.1)
                assert rare.any()
                groups = np.minimum((10 * p).astype(int), 9)
                rows.append(
                    dict(
                        domain=d,
                        rep=rep,
                        arm=r["arm"],
                        cap=int(r["cap"]),
                        seed=int(r["seed"]),
                        new=abs(p - y)[b >= 15].mean(),
                        rare=abs(p - y)[rare].mean(),
                        nrare=sum(rare),
                        calibration=abs(np.bincount(groups, p - y)).sum() / len(p),
                    )
                )
    write(out / "ablation.csv", rows)
    curve = []
    for cap in BUDGET:
        for metric in ["new", "rare", "calibration"]:

            def matrix(arm, metric=metric, cap=cap):
                return np.array(
                    [r[metric] for r in rows if r["cap"] == cap and r["arm"] == arm]
                ).reshape(4, 2, 16)

            rng = np.random.default_rng(21)
            idx = rng.integers(4, size=(10000, 4, 1, 1))
            refs = rng.integers(2, size=(10000, 4, 2, 1))
            seeds = rng.integers(16, size=(10000, 1, 1, 16))
            for arm in ARMS:
                v = matrix(arm)
                diff = v - matrix("random")
                u = diff[idx, refs, seeds].mean((1, 2, 3))
                curve.append(
                    dict(
                        cap=cap,
                        arm=arm,
                        metric=metric,
                        mae=v.mean(),
                        diff=diff.mean(),
                        lo=np.quantile(u, 0.025),
                        hi=np.quantile(u, 0.975),
                        upper3=np.quantile(u, 1 - 0.05 / 3),
                    )
                )
    write(out / "curve.csv", curve)
    chains = read(out / "chains.csv")
    x = np.linspace(-0.94, 0.94, 12)
    detail = []
    for r in chains:
        pred = float(r["intercept"]) + x * float(r["slope"])
        detail.append(
            dict(
                arm=r["arm"],
                state=r["state"],
                seed=r["seed"],
                mae=abs(pred - rates(x)[:, int(r["state"])]).mean(),
            )
        )
    write(out / "synthetic.csv", detail)
    write(
        out / "chain_summary.csv",
        [
            dict(
                arm=a,
                state=s,
                **bootstrap([r["mae"] for r in detail if r["arm"] == a and r["state"] == s]),
            )
            for a in sorted({r["arm"] for r in detail})
            for s in ["0", "1"]
        ],
    )
    return files
