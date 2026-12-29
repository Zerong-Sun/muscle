"""C1 conditional-coordinate stress study. Run from this folder with one CPU thread."""
import os
import time

START = time.perf_counter()
CPU = time.process_time()
for key in ("OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "OMP_NUM_THREADS",
            "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS", "ARROW_NUM_THREADS"):
    os.environ[key] = "1"

import argparse
import csv
from datetime import datetime
import hashlib
import json
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq
from scipy.integrate import quad
from scipy.special import ndtr, ndtri

pa.set_cpu_count(1)
pa.set_io_thread_count(1)
HERE = Path(__file__).resolve().parent
DIMS, SIZES, REPS = (2, 8, 32), (512, 2048, 8192), 32
METHODS = ("wide_all", "restore", "offset_010", "offset_035", "skip_ratio")
SHIFT = {"offset_010": .10, "offset_035": .35, "skip_ratio": .35}
ROOT = 412709
TARGET = ((.64, -4., 1.), (.23, 4., .9), (.13, .5, .42))
PROPOSAL = ((.375, -4., 1.12), (.375, 4., 1.12), (.25, 0., 4.))
NAMES = ("pb", "window", "r", "r2", "joint")
LIMITS = np.array([.02, .015, .08, .12, .04])


def file_sha(file):
    return hashlib.sha256(file.read_bytes()).hexdigest()


def signature(*arrays):
    h = hashlib.sha256()
    for x in arrays:
        h.update(x.tobytes())
    return h.hexdigest()


def stamp():
    return datetime.now().astimezone().isoformat(timespec="seconds")


def write(path, rows):
    with path.open("x", newline="") as f:
        out = csv.DictWriter(f, list(rows[0]), lineterminator="\n")
        out.writeheader()
        out.writerows(rows)


def dump(path, value):
    with path.open("x") as f:
        json.dump(value, f, indent=2, sort_keys=True, allow_nan=False)
        f.write("\n")


def truth():
    b = sum(w * ndtr(loc / scale) for w, loc, scale in TARGET)
    c = sum(w * (ndtr((1.15-loc)/scale) - ndtr((-.15-loc)/scale)) for w, loc, scale in TARGET)
    return np.array([b, c, 0., 1., 0.])


def density(z, mix):
    return sum(w * np.exp(-.5*((z-loc)/sd)**2) / (np.sqrt(2*np.pi)*sd) for w, loc, sd in mix)


def signs(d):
    return 1. - 2. * (np.arange(d) % 2)


def center(z, d):
    a = np.asarray(z)[..., None]
    return .7 * np.sin(.8 * a + 2*np.pi*np.arange(d)/d) + .35*signs(d)*np.tanh(a/2)


def second_integral(d, wide):
    # Tails beyond ±20 are negligible for the square of either outer peak.
    def integrand(z):
        value = density(z, TARGET)**2 / density(z, PROPOSAL)
        if wide:
            width2 = 1.6**2
            factor = width2 / np.sqrt(2 * width2 - 1)
            value *= factor**d * np.exp(np.sum(center(z, d)**2)/(2*width2-1))
        return value
    estimate, err = quad(integrand, -20, 20, epsabs=1e-12, epsrel=1e-11, points=[-4., .5, 4.])
    assert err < 1e-8 * estimate
    return estimate


def analytic():
    slow = 1 / second_integral(2, False)
    rows = {}
    for d in DIMS:
        broad = 1 / second_integral(d, True)
        for name in METHODS:
            offset = SHIFT.get(name, 0.)
            correct = broad if name == "wide_all" else slow * np.exp(-d * offset**2)
            rows[d, name] = dict(d=d, method=name, offset=offset, slow_fraction=slow,
                                 exact_fraction=correct, reported_limit=slow if name=="skip_ratio" else correct,
                                 max_shift=np.sqrt(np.log(slow/.08)/d), corrected=int(name!="skip_ratio"))
    return rows


def draw(d, n, rep):
    rng = np.random.default_rng([ROOT, d, n, rep])
    blocks = []
    for loc, width, length in [(4., 1.12, 3*n//8), (0., 4., n//8)]:
        u = (np.arange(length) + rng.random(length))/length
        v = loc + width * ndtri(u)
        blocks.extend((v, -v))
    return np.concatenate(blocks), rng.standard_normal((n, d))


def log_fast_ratio(name, y, mu):
    if name == "skip_ratio":
        return np.zeros(len(y))
    width = 1.6 if name == "wide_all" else 1.
    loc = 0. if name == "wide_all" else mu + SHIFT.get(name, 0.) * signs(y.shape[1])
    return y.shape[1]*np.log(width) + .5*(
        np.sum(((y-loc)/width)**2, axis=1) - np.sum((y-mu)**2, axis=1))


def simulate(name, d, n, rep):
    wall, cpu = time.perf_counter(), time.process_time()
    z, eps = draw(d, n, rep)
    mu = center(z, d)
    y = 1.6 * eps if name == "wide_all" else mu + SHIFT.get(name, 0.)*signs(d) + eps
    lw = np.log(density(z, TARGET)) - np.log(density(z, PROPOSAL)) + log_fast_ratio(name, y, mu)
    w = np.exp(lw-lw.max())
    w /= w.sum()
    r = (y-mu) @ signs(d)/np.sqrt(d)
    mask = np.abs(z-.5) <= .65
    c = w[mask]
    vals = w @ np.column_stack((z >= 0, mask, r, r**2, r*mask))
    assert np.isfinite(vals).all() and abs(w.sum()-1) < 1e-12
    row = dict(d=d, method=name, n=n, rep=rep, **dict(zip(NAMES, vals, strict=True)),
               ess_fraction=1/(n * (w@w)), max_weight=w.max(),
               inner_ess=c.sum()**2/(c@c) if c.size else 0., y_sha=signature(y),
               sample_sha=signature(z, r, w), wall_s=time.perf_counter()-wall,
               cpu_s=time.process_time()-cpu)
    return row, (z, r, w)


def evaluate(d, name, n, rows, theory):
    estimates = np.array([[float(row[k]) for k in NAMES] for row in rows])
    error = np.abs(estimates - truth())
    ind = np.random.default_rng([ROOT, d, n, 79]).integers(REPS, size=(9999, REPS))
    lo, hi, upper = np.quantile(error[ind].mean(1), [.025, .975, 1-.05/45], axis=0)
    metrics = [dict(d=d, method=name, n=n, metric=k, truth=truth()[j], mean=estimates[:,j].mean(),
                    mae=error[:,j].mean(), lo=lo[j], hi=hi[j], ucb=upper[j], limit=LIMITS[j])
               for j, k in enumerate(NAMES)]
    def col(k):
        return np.array([float(row[k]) for row in rows])
    good = (col("ess_fraction") >= .08) & (col("max_weight") <= .05) & (col("inner_ess") >= 10)
    reasons = [k for k, u, limit in zip(NAMES, upper, LIMITS, strict=True) if u > limit]
    if good.sum() < 30:
        reasons.append("weights")
    if theory["exact_fraction"] < .08:
        reasons.append("asymptotic")
    if not theory["corrected"]:
        reasons.append("invalid")
    outcome = dict(d=d, method=name, n=n, passed=int(not reasons), reasons="|".join(reasons),
                   ok_n=good.sum(), ess_ratio=col("ess_fraction").mean(),
                   ess_min=col("ess_fraction").min(), max_single=col("max_weight").max(),
                   theory=theory["exact_fraction"], pb_mae=error[:,0].mean(),
                   window_mae=error[:,1].mean(), mean_r=estimates[:,2].mean(),
                   r_mae=error[:,2].mean(), joint_mae=error[:,4].mean())
    return outcome, metrics


def main(out):
    if out.parent != HERE or out.exists():
        raise ValueError("choose a new directory under multi")
    assert file_sha(HERE/"PROTOCOL.md") == (HERE/"frozen.txt").read_text().splitlines()[1].split()[0]
    out.mkdir()
    dump(out/"plan.json", dict(start=stamp(), inputs={s:file_sha(HERE/s) for s in
        ("PROTOCOL.md","frozen.txt","study.py")}, seed=ROOT, reps=REPS, dims=DIMS, sizes=SIZES,
        methods=METHODS, numpy=np.__version__, pyarrow=pa.__version__, threads=pa.cpu_count()))
    theory = analytic()
    rows, metrics, decisions, archive = [], [], [], []
    for d in DIMS:
        for name in METHODS:
            for n in SIZES:
                data = []
                for rep in range(REPS):
                    row, (z, r, w) = simulate(name, d, n, rep)
                    data.append(row)
                    if n == max(SIZES) and rep == 0:
                        archive.append(pa.table(dict(d=np.full(n, d, np.int8), method=[name]*n,
                            rep=np.zeros(n, np.int8), sample=np.arange(n, dtype=np.int32),
                            z=z, residual=r, weight=w)))
                result, items = evaluate(d, name, n, data, theory[d, name])
                rows.extend(data)
                metrics.extend(items)
                decisions.append(result)
                print(d, name, n, result["passed"], result["reasons"],
                      format(result["ess_ratio"], ".4g"), flush=True)
    write(out/"runs.csv", rows)
    write(out/"summary.csv", decisions)
    write(out/"metrics.csv", metrics)
    write(out/"theory.csv", list(theory.values()))
    tab = pa.concat_tables(archive)
    pq.write_table(tab, out/"weights.parquet", compression="zstd", use_dictionary=["method"])
    assert tab.equals(pq.read_table(out/"weights.parquet", use_threads=False, pre_buffer=False))
    dump(out/"manifest.json", dict(outputs={p.name:file_sha(p) for p in out.iterdir()},
         jobs=len(rows), finish=stamp(), wall_s=time.perf_counter()-START, cpu_s=time.process_time()-CPU))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("out")
    main((HERE / parser.parse_args().out).resolve())
