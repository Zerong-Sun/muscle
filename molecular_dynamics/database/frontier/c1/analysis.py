"""C1 preregistered gates. Resample independent simulations, never individual frames."""
import os

for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS",
            "NUMEXPR_NUM_THREADS", "OMP_NUM_THREADS", "ARROW_NUM_THREADS"):
    os.environ[key] = "1"

import argparse
import csv
import json
import time
from pathlib import Path

import numpy as np

from kernels import BUDGETS, CHAINS, METHODS, REPS, ROOT, SYSTEMS
from reference import answer
from run import HERE, dump, sha, stamp, write

STAT = ["pb", "tail", "xavg"]
LIMIT = np.array([.04, .025, .075])
GAP = np.array([.01, .01, .02])
BOOT = 9999


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def integrity(folder):
    manifest = json.loads((folder / "manifest.json").read_text())
    for name, accepted in manifest["outputs"].items():
        if sha(folder / name) != accepted:
            raise ValueError("modified data " + name)
    for name, accepted in json.loads((folder / "plan.json").read_text())["inputs"].items():
        if sha(HERE / name) != accepted:
            raise ValueError("modified sampler " + name)
    return manifest


def group(rows, m, name, n, valid):
    wall, cpu = time.perf_counter(), time.process_time()
    r = sorted((v for v in rows if int(v["m"]) == m and v["method"] == name and int(v["n"]) == n),
               key=lambda v: int(v["rep"]))
    assert [int(v["rep"]) for v in r] == list(range(REPS))
    def values(key):
        return np.array([float(v[key]) for v in r])
    measures = np.column_stack([values(k) for k in STAT])
    truth = answer(m)
    diff = measures - truth
    losses = np.abs(diff)
    idx = np.random.default_rng([ROOT, 2, m]).integers(REPS, size=(BOOT, REPS))
    boot = losses[idx].mean(1)
    lo, hi, upper = np.quantile(boot, [.025, .975, 1-.05/9], axis=0)
    metrics = []
    for j, st in enumerate(STAT):
        metrics.append(dict(m=m, method=name, n=n, observable=st, truth=truth[j],
                            estimate=measures[:, j].mean(), bias=diff[:, j].mean(),
                            mae=losses[:, j].mean(), lo95=lo[j], hi95=hi[j],
                            ucb_family=upper[j], limit=LIMIT[j], passed=int(upper[j] <= LIMIT[j])))
    ok = ((values("min_state_ess") >= 10) & (values("kish_frac") >= .08) &
          (values("max_weight") <= .05) & (values("n_b") > 0) & (values("n_b") < n))
    pair = (values("ab") >= 2) & (values("ba") >= 2)
    reasons = []
    if not valid:
        reasons.append("no_support" if name == "missing" else "imbalance")
    if ok.sum() < 30:
        reasons.append("weight")
    if name in CHAINS and pair.sum() < 30:
        reasons.append("transitions")
    reasons.extend(s for s, bound, limit in zip(STAT, upper, LIMIT, strict=True) if bound > limit)
    if name == "thin" and not reasons:
        reasons.append("control_only")
    mse = np.mean(diff[:, 0] ** 2)
    equivalent = min(n, truth[0] * (1-truth[0]) / mse)
    out = dict(m=m, method=name, n=n, passed=int(not reasons), reasons="|".join(reasons),
               weight_ok=int(ok.sum()), both_ok=int(pair.sum()) if name in CHAINS else "",
               estimate=measures[:, 0].mean(), pb_mae=losses[:, 0].mean(), pb_rmse=np.sqrt(mse),
               worst_abs=losses[:, 0].max(), kish_fraction=values("kish_frac").mean(),
               largest_weight=values("max_weight").max(), occ_ess=values("occ_ess").mean(),
               equivalent_ess=equivalent)
    for field in ("target_calls", "raw_draws", "discarded", "bytes"):
        out[field] = int(values(field).sum())
    if values("proposed").sum() > 0:
        accept = values("accepted").sum()
        all_moves = values("proposed").sum()
        jumps = (values("ab") + values("ba")).sum()
        jump_try = (values("attempt_ab") + values("attempt_ba")).sum()
        out.update(ab=int(values("ab").sum()), ba=int(values("ba").sum()),
                   acceptance=accept/all_moves, jump_accept=jumps/jump_try if jump_try else "",
                   jump_per_move=jumps/all_moves)
    else:
        out.update(ab="", ba="", acceptance="", jump_accept="", jump_per_move="")
    wall_jobs = values("wall_s")
    for field in ("generate_s", "io_s", "validation_s", "wall_s", "cpu_s"):
        out[field] = values(field).sum()
    out.update(gate_s=time.perf_counter()-wall, gate_cpu_s=time.process_time()-cpu)
    cost = wall_jobs + out["gate_s"]/REPS
    out.update(total_wall_s=cost.sum(), total_cpu_s=out["cpu_s"] + out["gate_cpu_s"],
               occ_ess_per_h=3600 * out["occ_ess"]/cost.mean(),
               mse_ess_per_h=3600 * equivalent/cost.mean() if not reasons else "")
    return out, metrics, boot, cost[idx].mean(1), losses.mean(0)


def compare(m, baseline, name, first, fixed):
    a, b = first.get((m, baseline)), first.get((m, name))
    d = dict(m=m, reference=baseline, method=name, ref_n=a[0]["n"] if a else "",
             n=b[0]["n"] if b else "", decision="unqualified",
             delta_pb="", delta_tail="", delta_xavg="", ub_pb="", ub_tail="", ub_xavg="",
             zero_margin="", speed="", lower="", upper="", cold_speed="", cold_lower="",
             pack32="", certified_tier="")
    if not a or not b:
        return d
    delta = b[4] - a[4]
    ub = np.quantile(b[2] - a[2], 1-.05/27, axis=0)
    d.update(delta_pb=delta[0], delta_tail=delta[1], delta_xavg=delta[2],
             ub_pb=ub[0], ub_tail=ub[1], ub_xavg=ub[2],
             zero_margin=int(np.all(ub <= 0)))
    if (ub > GAP).any():
        d.update(decision="inferior_or_uncertain")
        return d
    ratio = a[3] / b[3]
    low, high = np.quantile(ratio, [.05/9, 1-.05/9])
    x, y = a[0]["total_wall_s"], b[0]["total_wall_s"]
    cold_low = np.quantile((a[3] + fixed)/(b[3] + fixed), .05/9)
    d.update(decision="qualified", speed=x/y, lower=low, upper=high,
             cold_speed=(x/REPS+fixed)/(y/REPS+fixed), cold_lower=cold_low,
             pack32=(x+fixed)/(y+fixed), certified_tier=max(
                 v for v in (0, 3, 10, 100) if low >= v))
    return d


def analyze(folder, output):
    if output.parent != HERE or output.exists():
        raise ValueError("choose an unused report directory in c1")
    wall, cpu = time.perf_counter(), time.process_time()
    manifest = integrity(folder)
    fixed = manifest["setup_wall_s"] + manifest["reference_wall_s"]
    rows = read(folder / "runs.csv")
    balance = read(folder / "balance.csv")
    overlap = read(folder / "overlap.csv")
    summary, metrics, comparisons, first = [], [], [], {}
    for m in SYSTEMS:
        for name in METHODS:
            v = [r for r in balance if r["method"] == name and int(r["m"]) == m]
            assert len(v) == (4 if name == "bridge" else int(name in CHAINS))
            supported = [float(r["missing_mass"]) for r in overlap
                         if r["method"] == name and int(r["m"]) == m]
            assert len(supported) == 1
            valid = not supported[0] and all(int(r["reversible"]) for r in v)
            for n in BUDGETS:
                res = group(rows, m, name, n, valid)
                summary.append(res[0])
                metrics.extend(res[1])
                if res[0]["passed"]:
                    first.setdefault((m, name), res)
        for base in ("local", "is"):
            for name in ("direct", "delayed", "is", "balanced", "bridge"):
                if base != name:
                    comparisons.append(compare(m, base, name, first, fixed))
    output.mkdir()
    write(output / "summary.csv", summary)
    write(output / "metrics.csv", metrics)
    write(output / "comparisons.csv", comparisons)
    dump(output / "accounting.json", dict(finished=stamp(), bootstrap=BOOT,
         protocol=sha(HERE / "PROTOCOL.md"), program=sha(HERE / "analysis.py"),
         manifest=sha(folder / "manifest.json"),
         tables={f.name: sha(f) for f in output.glob("*.csv")},
         gate_total_s=sum(r["gate_s"] for r in summary),
         gate_total_cpu_s=sum(r["gate_cpu_s"] for r in summary),
         analysis_wall_s=time.perf_counter()-wall, analysis_cpu_s=time.process_time()-cpu,
         fixed_s=fixed))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("out")
    parser.add_argument("--input", type=Path, default=Path("results"))
    args = parser.parse_args()
    source = (HERE / args.input).resolve()
    if source.parent != HERE:
        raise ValueError("choose a run in c1")
    analyze(source, (HERE / args.out).resolve())
