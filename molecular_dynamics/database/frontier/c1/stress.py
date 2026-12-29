"""New support challenge. The proposal generator never sees the case ID."""
import argparse
import time

from run import HERE, digest, dump, frame, sha, stamp, write
import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq
from scipy.special import ndtr, ndtri

ROOT2, REPEATS = 91307, 32
SIZES = (128, 512, 2048, 8192)
ARMS = ("plain", "mirror", "wide", "wide_mirror")
CASES = {"center": (0., .45), "offset": (1.35, .38)}


def components(name, n):
    broad = n // 4 if name.startswith("wide") else 0
    outer = (n - broad) // 2
    if "mirror" in name:
        return [(4., 1.12, outer), (0., 4., broad // 2)]
    return [(4., 1.12, outer), (-4., 1.12, outer), (0., 4., broad)]


def propose(name, n, rep):
    rng = np.random.default_rng([ROOT2, n, rep])
    blocks = []
    for loc, std, num in components(name, n):
        if not num:
            continue
        if "mirror" in name:
            u = (np.arange(num) + rng.random(num)) / num
            y = loc + std * ndtri(u)
            blocks.extend([y, -y])
        else:
            blocks.append(loc + std * rng.standard_normal(num))
    return np.concatenate(blocks)


def density(z, loc, std):
    return np.exp(-.5 * ((z - loc) / std) ** 2) / (std * np.sqrt(2 * np.pi))


def proposal_pdf(name, z):
    p = (density(z, -4, 1.12) + density(z, 4, 1.12)) * .5
    return .75 * p + .25 * density(z, 0, 4) if name.startswith("wide") else p


def solution(case):
    c, scale = CASES[case]
    p = np.array([.64, .23, .13])
    loc, sd = np.array([-4, 4, c]), np.array([1, .9, scale])
    return np.array([p @ ndtr(loc / sd),
                     p @ (ndtr((c + .65 - loc) / sd) - ndtr((c - .65 - loc) / sd))])


def evaluate(case, name, z):
    c, scale = CASES[case]
    p = .64 * density(z, -4, 1.) + .23 * density(z, 4, .9) + .13 * density(z, c, scale)
    w = p / proposal_pdf(name, z)
    w /= w.sum()
    mask = np.abs(z - c) <= .65
    inside = w[mask]
    inner = inside.sum() ** 2 / (inside @ inside) if inside.size else 0.
    return w, dict(pb=w[z >= 0].sum(), p_window=inside.sum(), hits=mask.sum(),
                   ess_inner=inner, max_weight=w.max(), ess_ratio=1 / ((w @ w) * len(z)))


def no_hit(case, name, n):
    c = CASES[case][0]
    a, b = c - .65, c + .65
    miss = 1.
    for loc, std, num in components(name, n):
        if not num:
            continue
        def cdf(x, mu=loc, sigma=std):
            return ndtr((x - mu) / sigma)
        if "mirror" in name:
            intervals = [(a, b)] if c == 0 else [(a, b), (-b, -a)]
            start = np.arange(num)
            hit = sum(np.maximum(0., np.minimum(start + 1, num * cdf(hi)) -
                                 np.maximum(start, num * cdf(lo))) for lo, hi in intervals)
            miss *= (1 - hit).prod()
        else:
            miss *= (1 - (cdf(b) - cdf(a))) ** num
    return miss


def compute(out):
    start, cpu = time.perf_counter(), time.process_time()
    assert (HERE / "stress_frozen.txt").read_text().splitlines()[1].split()[0] == sha(HERE/"STRESS.md")
    if out.parent != HERE or out.exists():
        raise ValueError("new C1 directory required")
    out.mkdir()
    inputs = {s: sha(HERE/s) for s in ("STRESS.md", "stress_frozen.txt", "stress.py", "kernels.py", "run.py")}
    dump(out/"plan.json", dict(start=stamp(), inputs=inputs, seed=ROOT2, reps=REPEATS,
                               methods=ARMS, sizes=SIZES))
    rows, summary, keep = [], [], []
    for name in ARMS:
        for n in SIZES:
            groups = {case: [] for case in CASES}
            for rep in range(REPEATS):
                tick = time.perf_counter()
                z = propose(name, n, rep)
                gen_s = time.perf_counter() - tick
                for case in CASES:
                    tick = time.perf_counter()
                    w, r = evaluate(case, name, z)
                    r.update(case=case, method=name, n=n, rep=rep, sha=digest(z, w),
                             gen_shared_s=gen_s, score_s=time.perf_counter()-tick)
                    groups[case].append(r)
                    rows.append(r)
                    if n == max(SIZES) and not rep:
                        keep.append(frame(4, name + "_" + case, rep, z, w))
            for case, subset in groups.items():
                tick = time.perf_counter()
                def col(key, data=subset):
                    return np.array([r[key] for r in data])
                x = np.column_stack((col("pb"), col("p_window")))
                truth = solution(case)
                err = np.abs(x-truth)
                idx = np.random.default_rng([ROOT2, n]).integers(REPEATS, size=(9999, REPEATS))
                upper = np.quantile(err[idx].mean(1), 1-.05/8, axis=0)
                ok = (col("ess_ratio") >= .08) & (col("max_weight") <= .05) & (col("ess_inner") >= 10)
                summary.append(dict(case=case, method=name, n=n, pb_true=truth[0], pb=x[:, 0].mean(),
                    window_true=truth[1], window=x[:, 1].mean(), pb_mae=err[:, 0].mean(),
                    pb_ucb=upper[0], window_mae=err[:, 1].mean(), window_ucb=upper[1],
                    no_hit_theory=no_hit(case, name, n), no_hit_n=int((col("hits")==0).sum()),
                    mean_ess_frac=col("ess_ratio").mean(), min_inner=col("ess_inner").min(),
                    ok_n=int(ok.sum()), passed=int(ok.sum()>=30 and (upper <= [.02, .015]).all()),
                    gate_s=time.perf_counter()-tick))
    write(out/"runs.csv", rows)
    write(out/"summary.csv", summary)
    pq.write_table(pa.concat_tables(keep), out/"weights.parquet", compression="zstd",
                   use_dictionary=["chain", "method"])
    dump(out/"manifest.json", dict(outputs={p.name:sha(p) for p in out.iterdir()},
                                   wall_s=time.perf_counter()-start, cpu_s=time.process_time()-cpu))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("out")
    compute((HERE / parser.parse_args().out).resolve())
