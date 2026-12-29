"""Analyze independent ensembles, never child trajectories, as sampling units."""

import argparse
import csv
import json
import math
from pathlib import Path

import engine as e
import numpy as np
import pyarrow.parquet as pq
from run import now, table
from scipy.stats import t

BASE = e.HERE / "results/2026-12-30"


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def cols(path):
    tbl = pq.read_table(path, use_threads=False)
    return {k: tbl[k].to_numpy() for k in tbl.column_names}


def source_check(out, n):
    meta = json.loads((out / "manifest.json").read_text())
    for base, files in (
        (e.HERE if n == 1 else e.HERE / "extension", meta["code"]),
        (out, meta["outputs"]),
    ):
        for k, h in files.items():
            if not e.matches(base / k, h):
                raise ValueError("changed input " + k)


def ess(weights):
    x = np.asarray(weights).ravel()
    if np.any(x < 0) or not np.isfinite(x).all():
        raise ValueError("invalid family")
    return (x.sum() ** 2 / (x @ x), x.max() / x.sum()) if x.sum() else (0.0, 1.0)


def gates(a, roots, ids, injection=True, steady=0.0, drift=0.0, lo=1.0, hi=1.0, err=0.0):
    _, idx = np.unique(ids, return_inverse=True)
    ne, share = ess(np.bincount(idx, weights=a))
    nr, big = ess(roots)
    failed = []
    if not injection:
        failed.append("wrong_source")
    if not 0 <= err <= 1e-10:
        failed.append("mass")
    if min(ne, nr) < 32 or max(share, big) > 0.1:
        failed.append("ancestry")
    if not (abs(steady) <= 0.01 and 0 <= drift <= 0.20):
        failed.append("unsteady")
    if not (math.exp(-0.16) <= lo <= hi <= math.exp(0.16)):
        failed.append("accuracy")
    return "|".join(failed) or "pass"


def traces(root):
    d = cols(root / "lineage.parquet")
    pol = cols(root / "policy.parquet")
    runs = read(root / "runs.csv")
    roots = cols(root / "families.parquet")["arrived"].reshape(len(runs), e.N)
    result = []
    for k, r in enumerate(runs):
        if int(r["rep"]) != 0:
            continue
        arm = e.NAMES.index(r["method"])
        h = int(r["height"])
        mask = (d["arm"] == arm) & (d["height"] == h)
        z = {key: val[mask].reshape(-1, e.N) for key, val in d.items()}
        p = z["parent"].astype(int)
        rows = np.arange(len(p))[:, None]
        seq = z["block"][:, 0].astype(int)
        keep = np.diff(seq) == 1
        b = pol["bin"][pol["run"] == k]
        new, pre = z["end"], z["after_walk"]
        w, wo = z["weight_in"], z["weight_out"]
        if (
            not np.array_equal(pre[rows, p], new)
            or not np.array_equal(new[:-1][keep], z["start"][1:][keep])
            or not np.array_equal(wo[:-1][keep], w[1:][keep])
            or not np.array_equal(z["root"][rows, p][:-1][keep], z["root"][1:][keep])
        ):
            raise ArithmeticError("broken lineage")
        err = max(
            np.max(abs(((b[pre] == i) * w).sum(1) - ((b[new] == i) * wo).sum(1))) for i in set(b)
        )
        if err > 1e-10 or np.any(w <= 0) or np.any(wo <= 0):
            raise ArithmeticError("trace mass changed")
        full = len(seq) == int(r["blocks"])
        hit = z["hit"] * w * z["production"]
        if full:
            ledger = np.bincount(z["root"].ravel(), weights=hit.ravel(), minlength=e.N)
            np.testing.assert_allclose(ledger, roots[k], rtol=1e-12, atol=1e-13)
        result.append(
            dict(
                height=h,
                method=r["method"],
                blocks=len(seq),
                full=int(full),
                max_bin_error=err,
                recorded_hits=hit.sum(),
                verified=1,
            )
        )
    return result


def summarize(root, n):
    source_check(root, n)
    rows = read(root / "runs.csv")
    count = 96 if n == 1 else 576
    fam = cols(root / "families.parquet")["arrived"].reshape(len(rows), count)
    data = cols(root / "blocks.parquet")
    start = np.r_[0, np.cumsum(np.bincount(data["run"]))]
    summaries = []
    curves = []
    ratios = []
    negatives = []
    methods = e.NAMES if n == 1 else ("direct", "pilot4", "pilot1", "stratified")
    cases = (0, 6) if n == 1 else (6,)
    corr = len(cases) * len(methods)
    for h in cases:
        ref = e.truth(h)
        j = ref["flux"]
        dt = ref["dt"]
        groups = {}
        for arm, name in enumerate(methods):
            idx = [i for i, r in enumerate(rows) if int(r["height"]) == h and r["method"] == name]

            def col(key, idx=idx):
                return np.array([float(rows[i][key]) for i in idx])

            if len(idx) != 64 or len(set(col("rep"))) != 64:
                raise ArithmeticError("missing repetitions")
            budget = col("trial_ticks") + col("steps")
            if np.any(budget != count * (e.BURN + e.LENGTH)):
                raise ArithmeticError("budget")
            origins = fam[idx]
            a = col("weight")
            np.testing.assert_allclose(a, origins.sum(1), atol=1e-12, rtol=1e-12)
            ne, share = ess(a)
            nr, big = ess(origins)
            step = 4 if n == 1 else 8
            ticks = np.array([data["weight"][start[i] : start[i + 1]] for i in idx])
            prod = ticks[:, -e.LENGTH // step :]
            np.testing.assert_allclose(a, prod.sum(1), atol=1e-12, rtol=1e-12)
            q, b, alpha, _, _ = e.model(h)
            k, _, _, jf = e.solve(q, b, alpha)
            steady = float(alpha @ np.linalg.matrix_power(k, int(col("warm")[0])) @ b / jf - 1)
            for phase, block, parts in (
                ("burn", ticks[:, : -prod.shape[1]], 16),
                ("measure", prod, 32),
            ):
                length = 0
                total = np.zeros(64)
                for y in np.array_split(block, parts, axis=1):
                    value = y.sum(1)
                    length += y.shape[1] * step
                    total += value
                    estimate = total / length / dt
                    curves.append(
                        dict(
                            height=h,
                            method=name,
                            phase=phase,
                            ticks=length,
                            flux=value.mean() / (y.shape[1] * step * dt),
                            running=estimate.mean(),
                            se=estimate.std(ddof=1) / 8,
                            reference=j,
                        )
                    )
            x = col("flux") / j
            delta = (col("early") - col("late")) / j
            drift = abs(delta.mean()) + 1.96 * delta.std(ddof=1) / 8
            err = max(col(key).max() for key in ("mass_error", "bin_error", "expected_error"))
            indices = e.rng(h, arm, n, 101).integers(64, size=(10000, 64))
            lo, hi = np.quantile(x[indices].mean(1), [0.025, 0.975])
            radius = t.ppf(1 - 0.025 / corr, 63) * x.std(ddof=1) / 8
            low = x.mean() - radius
            high = x.mean() + radius
            verdict = gates(a, origins, col("rep"), True, steady, drift, low, high, err)
            if name == methods[-1]:
                for case, source, ids, stat in (
                    ("wrong_A", False, col("rep"), steady),
                    ("shared_root", True, np.zeros(64), steady),
                    ("first_tick", True, col("rep"), ref["startup_error"]),
                ):
                    decision = gates(a, origins, ids, source, stat, drift, low, high, err)
                    negatives.append(
                        dict(
                            height=h,
                            method=name,
                            control=case,
                            decision=decision,
                            first_block_weight=ticks[:, 0].sum(),
                            independent=len(set(ids)),
                        )
                    )
                    if decision == "pass":
                        raise ArithmeticError("negative control passed")
            small = x.reshape(8, 8)
            cover = (
                abs(small.mean(1) - 1) <= t.ppf(0.975, 7) * small.std(axis=1, ddof=1) / np.sqrt(8)
            ).sum()
            mse = (x - 1) ** 2
            cpu = col("cpu_s")
            wall = col("wall_s")
            groups[name] = (mse, cpu, wall, indices)
            ok = verdict == "pass"
            summaries.append(
                dict(
                    height=h,
                    method=name,
                    decision=verdict,
                    repeats=len(idx),
                    zero_count=int(sum(a == 0)),
                    fallback=int(col("fallback").sum()),
                    budget=int(budget[0]),
                    ref_flux=j,
                    relative_flux=x.mean(),
                    relative_sd=x.std(ddof=1),
                    flux=x.mean() * j,
                    flux_lo95=lo * j,
                    flux_hi95=hi * j,
                    simultaneous_lo=low * j,
                    simultaneous_hi=high * j,
                    reported_mfpt=1 / (x.mean() * j) if ok else "",
                    mfpt_lo=1 / (high * j) if ok else "",
                    mfpt_hi=1 / (low * j) if ok else "",
                    coverage8=int(cover),
                    eff_reps=ne,
                    eff_roots=nr,
                    max_share=share,
                    max_root=big,
                    final_roots=col("final_roots").mean(),
                    end_ess=col("end_ess").mean(),
                    burn_error=steady,
                    drift_bound=drift,
                    mass_check=err,
                    signed_mean=col("observed_drift").mean(),
                    relative_mse=mse.mean(),
                    relative_variance=x.var(ddof=1),
                    cpu_mean=cpu.mean(),
                    wall_mean=wall.mean(),
                    cpu_variance=cpu.mean() * x.var(ddof=1),
                    step_variance=budget[0] * x.var(ddof=1),
                    cpu_mse=cpu.mean() * mse.mean(),
                    step_mse=budget[0] * mse.mean(),
                )
            )
        comparisons = ("direct", "uniform", "cells") if n == 1 else ("direct", "pilot4", "pilot1")
        tail = 0.025 if n == 1 else 0.025 / len(comparisons)
        for name, (m, c, w, i) in groups.items():
            for baseline in comparisons:
                if baseline == name:
                    continue
                mm, cc, ww, ii = groups[baseline]
                result = dict(height=h, method=name, baseline=baseline, coverage=1 - 2 * tail)
                for metric, raw, refcost in (
                    ("steps", np.ones_like(m), np.ones_like(mm)),
                    ("cpu", c, cc),
                    ("wall", w, ww),
                ):
                    value = (mm.mean() * refcost.mean()) / (m.mean() * raw.mean())
                    gain = (mm[ii].mean(1) * refcost[ii].mean(1)) / (m[i].mean(1) * raw[i].mean(1))
                    low, high = np.quantile(gain, [tail, 1 - tail])
                    result.update({metric: value, metric + "_lo": low, metric + "_hi": high})
                ratios.append(result)
    return dict(summary=summaries, curves=curves, gains=ratios, rejection=negatives)


def analyze(base):
    for n in (1, 2):
        start = now()
        root = base / f"C2-00{n}"
        tables = summarize(root, n)
        if n == 1:
            tables["trace_checks"] = traces(root)
        out = root / "analysis"
        out.mkdir(exist_ok=False)
        for name, rows in tables.items():
            table(out, name + ".csv", rows)
        wall, cpu = now() - start
        meta = dict(
            wall_s=wall,
            cpu_s=cpu,
            bootstrap=10000,
            code=e.digest(Path(__file__)),
            outputs={p.name: e.digest(p) for p in sorted(out.iterdir())},
        )
        (out / "manifest.json").write_text(json.dumps(meta, indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--base", type=Path, default=BASE)
    opt = parser.parse_args()
    if not opt.base.resolve().is_relative_to(e.HERE):
        raise ValueError("outside C2")
    analyze(opt.base)
