"""Single-process and four-thread checks on independent three-dimensional particles."""

from concurrent.futures import ThreadPoolExecutor
from contextlib import nullcontext
from hashlib import sha256
from time import perf_counter, process_time

import numpy as np

from e2.v1.run import DT, SD, K, N, T, features, force, reflect
from study import BASE, bootstrap, read, write

EXTRA = [BASE / "e2/v1/run.py"]
ARMS = ["target", "strict", "threaded", "end_only"]
R = 12


def batchforce(pre, model, pool):
    if pool is None:
        return force(pre, model)
    futures = [pool.submit(force, x, model) for x in pre]
    return np.stack([f.result() for f in futures])


def simulate(model, dim, arm, seed, pool):
    rng = np.random.default_rng(seed)
    path = np.empty((N, T + 1, 3))
    x = np.full((N, dim), -1.0)
    path[:, 0] = -1
    cursor = np.zeros(N, int)
    prefix = np.zeros(K + 1, int)
    target = draft = blocks = 0
    if arm == "target":
        for t in range(T):
            x += DT * force(x, model) + SD * rng.normal(size=x.shape)
            path[:, t + 1] = x[:, :3]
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
                # Evaluate all pre-step states in one vectorized call or four tasks.
                pre = trail[:-1]
                delta = DT * (batchforce(pre, model, pool) + 0.35 * pre) / SD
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
                prefix += np.bincount(
                    np.minimum(first, T - cursor[ids]), minlength=K + 1
                )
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
                path[chosen, cursor[chosen] + j + 1] = trail[j + 1, sel, :3]
            x[ids] = trail[take, np.arange(n)]
            cursor[ids] += take
    assert np.isfinite(path).all()
    stats = dict(
        target_calls=target,
        draft_calls=draft,
        blocks=blocks,
        accepted_per_block=prefix @ np.arange(K + 1) / blocks
        if arm == "strict"
        else "",
        **{
            f"prefix{i}": int(q) if arm == "strict" else ""
            for i, q in enumerate(prefix)
        },
    )
    return path, stats


def predict(out):
    rows = []
    for model in ["harmonic", "double"]:
        for atoms in [3, 12]:
            for rep in range(R):
                for a in np.roll(ARMS, rep % 4):
                    seed = (
                        90100
                        + 1000 * atoms
                        + 100 * int(model == "double")
                        + rep * 5
                        + [0, 1, 1, 2][ARMS.index(a)]
                    )
                    t, c = perf_counter(), process_time()
                    with (
                        ThreadPoolExecutor(max_workers=4)
                        if a == "threaded"
                        else nullcontext()
                    ) as pool:
                        path, stats = simulate(
                            model,
                            3 * atoms,
                            "strict" if a == "threaded" else a,
                            seed,
                            pool,
                        )
                    timing = dict(wall_s=perf_counter() - t, cpu_s=process_time() - c)
                    # Joint sign projection with both time and cross-coordinate dependence.
                    joint = np.bincount(
                        (path[:, [8, 24], :] > 0).reshape(N, -1) @ (2 ** np.arange(6)),
                        minlength=64,
                    )
                    rows.append(
                        dict(
                            model=model,
                            atoms=atoms,
                            rep=rep,
                            arm=a,
                            seed=seed,
                            n=N,
                            **timing,
                            **stats,
                            xyz_digest=sha256(path.tobytes()).hexdigest(),
                            joint_xyz=" ".join(map(str, joint)),
                            **features(path[:, :, 0]),
                        )
                    )
    write(out / "acceptance.csv", rows)
    return []


def score(out):
    rows = read(out / "acceptance.csv")
    errors = []
    summary = []
    for model in ["harmonic", "double"]:
        for atoms in [3, 12]:
            g = {
                (r["arm"], int(r["rep"])): r
                for r in rows
                if r["model"] == model and int(r["atoms"]) == atoms
            }
            for arm in ARMS[1:]:
                group = []
                for i in range(R):
                    a, b = g[arm, i], g["target", i]
                    if arm == "threaded":
                        assert a["xyz_digest"] == g["strict", i]["xyz_digest"]

                    def diff(k, a=a, b=b):
                        return (
                            np.fromstring(a[k], sep=" ") - np.fromstring(b[k], sep=" ")
                        ) / N

                    group.append(
                        dict(
                            model=model,
                            atoms=atoms,
                            arm=arm,
                            rep=i,
                            tv=max(
                                abs(diff("joint")).sum(), abs(diff("joint_xyz")).sum()
                            )
                            / 2,
                            ks=abs(diff("first").cumsum()).max(),
                            lag=abs(float(a["corr"]) - float(b["corr"])),
                            timing_wall=float(a["wall_s"]) - float(b["wall_s"]),
                            timing_cpu=float(a["cpu_s"]) - float(b["cpu_s"]),
                            timing_thread_delta=float(a["wall_s"])
                            - float(g["strict", i]["wall_s"]),
                        )
                    )
                errors.extend(group)
                info = dict(model=model, atoms=atoms, arm=arm)
                for k in list(group[0])[4:]:
                    v = [r[k] for r in group]
                    stats = bootstrap(v)
                    u = np.random.default_rng(562).choice(v, (10000, R)).mean(1)
                    info.update({k + "_" + key: value for key, value in stats.items()})
                    info[k + "_upper"] = np.quantile(u, 1 - 0.05 / 3)
                summary.append(info)
    write(out / "errors.csv", errors)
    write(out / "curve.csv", summary)
    return []


def check(out):
    assert len(read(out / "acceptance.csv")) == 4 * 4 * R
    for r in read(out / "acceptance.csv"):
        assert all(
            sum(map(int, r[k].split())) == N for k in ["first", "joint", "joint_xyz"]
        )
        if r["arm"] in ["threaded", "strict"]:
            assert sum(int(r[f"prefix{i}"]) for i in range(5)) == int(r["blocks"])
