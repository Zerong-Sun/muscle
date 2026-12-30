"""Four-step Gaussian reflection coupling. Independent trajectory batches on one CPU."""

from time import perf_counter, process_time

import numpy as np
from study import bootstrap, read, write

N, T, K, R = 8192, 32, 4, 12
DT, SD = 0.14, np.sqrt(0.08)
ARMS = ["target", "strict", "end_only"]


def force(x, model):
    return -x if model == "harmonic" else -x + 1.4 * np.tanh(2 * x)


def reflect(z, d):
    # Reflect the innovation across the plane normal to the mean difference.
    return z - 2 * (z * d).sum(-1, keepdims=True) * d / np.maximum(
        (d * d).sum(-1, keepdims=True), 1e-300
    )


def simulate(model, dim, arm, seed):
    rng = np.random.default_rng(seed)
    path = np.empty((N, T + 1))
    x = np.full((N, dim), -1.0)
    path[:, 0] = -1
    cursor = np.zeros(N, int)
    prefix = np.zeros(K + 1, int)
    target = draft = blocks = 0
    if arm == "target":
        for t in range(T):
            x += DT * force(x, model) + SD * rng.normal(size=x.shape)
            path[:, t + 1] = x[:, 0]
        target = N * T
    else:
        while True:
            ids = np.flatnonzero(cursor < T)
            n = len(ids)
            if not n:
                break
            blocks += n
            z = rng.normal(size=(K, n, dim))
            trail = np.empty((K + 1, n, dim))
            trail[0] = x[ids]
            for j in range(K):
                trail[j + 1] = (1 - 0.35 * DT) * trail[j] + SD * z[j]
            draft += K * n
            if arm == "strict":
                # Evaluate all pre-step states in one vectorized call.
                pre = trail[:-1]
                delta = DT * (force(pre, model) + 0.35 * pre) / SD
                log_ratio = ((z - 0.5 * delta) * delta).sum(-1)
                reject = np.log(rng.random((K, n))) > log_ratio
                first = np.where(reject.any(0), reject.argmax(0), K)
                active = first < K
                col = np.flatnonzero(active)
                row = first[col]
                d = delta[row, col]
                noise = z[row, col]
                trail[row + 1, col] += SD * (d + reflect(noise, d) - noise)
                count = np.minimum(first + 1, K)
                prefix += np.bincount(np.minimum(first, T - cursor[ids]), minlength=K + 1)
                target += K * n
            else:
                # Last conditional is exact given an uncorrected prefix.
                trail[-1] += DT * (force(trail[-2], model) + 0.35 * trail[-2])
                count = np.full(n, K)
                target += n
            take = np.minimum(count, T - cursor[ids])
            for j in range(K):
                sel = take > j
                chosen = ids[sel]
                path[chosen, cursor[chosen] + j + 1] = trail[j + 1, sel, 0]
            x[ids] = trail[take, np.arange(n)]
            cursor[ids] += take
    assert np.isfinite(path).all()
    stats = dict(
        target_calls=target,
        draft_calls=draft,
        blocks=blocks,
        accepted_per_block=prefix @ np.arange(K + 1) / blocks if arm == "strict" else "",
        **{f"prefix{i}": int(q) if arm == "strict" else "" for i, q in enumerate(prefix)},
    )
    return path, stats


def features(x):
    sign = x[:, [4, 8, 16, 32]] >= 0
    joint = np.bincount(sign @ [1, 2, 4, 8], minlength=16)
    hit = x[:, 1:] >= 0
    first = np.where(hit.any(1), hit.argmax(1), T)
    counts = np.bincount(first, minlength=T + 1)
    corr = np.corrcoef(x[:, 1:-4].ravel(), x[:, 5:].ravel())[0, 1]
    return dict(joint=" ".join(map(str, joint)), first=" ".join(map(str, counts)), corr=corr)


def predict(out):
    rows = []
    for model in ["harmonic", "double"]:
        for dim in [1, 4, 16]:
            for rep in range(R):
                for i in np.roll(np.arange(3), rep % 3):
                    arm = ARMS[i]
                    seed = 13100 + dim * 1000 + int(model == "double") * 100000 + rep * 10 + int(i)
                    t, p = perf_counter(), process_time()
                    path, stats = simulate(model, dim, arm, seed)
                    rows.append(
                        dict(
                            model=model,
                            dim=dim,
                            rep=rep,
                            arm=arm,
                            seed=seed,
                            n=N,
                            steps=T,
                            wall_s=perf_counter() - t,
                            cpu_s=process_time() - p,
                            **stats,
                            **features(path),
                        )
                    )
    write(out / "acceptance.csv", rows)
    return []


def score(out):
    rows = read(out / "acceptance.csv")

    def freq(r, k):
        v = np.fromstring(r[k], sep=" ")
        assert v.sum() == N
        return v / N

    detail = []
    curve = []
    for model in ["harmonic", "double"]:
        for dim in [1, 4, 16]:
            block = {
                (r["arm"], int(r["rep"])): r
                for r in rows
                if r["model"] == model and int(r["dim"]) == dim
            }
            for arm in ARMS:
                group = []
                for rep in range(R):
                    a, b = block[arm, rep], block["target", rep]
                    group.append(
                        dict(
                            model=model,
                            dim=dim,
                            arm=arm,
                            rep=rep,
                            joint_tv=abs(freq(a, "joint") - freq(b, "joint")).sum() / 2,
                            first_ks=abs((freq(a, "first") - freq(b, "first")).cumsum()).max(),
                            lag4=abs(float(a["corr"]) - float(b["corr"])),
                            wall_s=float(a["wall_s"]),
                            cpu_s=float(a["cpu_s"]),
                            wall_delta=float(a["wall_s"]) - float(b["wall_s"]),
                            cpu_delta=float(a["cpu_s"]) - float(b["cpu_s"]),
                            evaluations_per_step=int(a["target_calls"]) / (N * T),
                        )
                    )
                detail.extend(group)
                for metric in list(group[0])[4:]:
                    v = np.array([r[metric] for r in group])
                    u = np.random.default_rng(562).choice(v, (10000, R)).mean(1)
                    curve.append(
                        dict(
                            model=model,
                            dim=dim,
                            arm=arm,
                            metric=metric,
                            **bootstrap(v),
                            upper3=np.quantile(u, 1 - 0.05 / 3),
                        )
                    )
    write(out / "errors.csv", detail)
    write(out / "cost_curve.csv", curve)
    return []
