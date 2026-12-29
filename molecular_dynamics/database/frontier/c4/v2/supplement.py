"""Single-factor follow-up on the triple well. Change only the allocation of extra starts."""

import argparse
import json
import platform
import tempfile
import time
from datetime import datetime
from pathlib import Path

import numpy as np

from ..v1.evaluate import check_draws, panel, reference, residuals
from ..v1.fit import check_support, projected, valid
from ..v1.model import CFG, fragments, moments, process, stream
from ..v1.predict import check_freeze, cost, digest, write_json, write_table
from ..v1.run import ARCHIVE, checksums, compare_tables, rows
from ..v1.score import log_error, loss

HERE = Path(__file__).resolve().parent
RANKING = ARCHIVE / "navigation.csv"
RESULT = HERE / "results" / "2026-12-29" / "C4-003"
NAME = "triple"
ARMS = ("baseline", "uniform", "targeted")
EXTRA = 18432


def inputs():
    check_freeze(ARCHIVE)
    expected = json.loads((ARCHIVE / "manifest.json").read_text())["sha256"][RANKING.name]
    if digest(RANKING) != expected:
        raise ValueError("calibration ranking changed")
    targets = [
        int(r["index"]) for r in rows(RANKING) if r["system"] == NAME and r["method"] == "galerkin"
    ]
    if targets != [15, 11, 9]:
        raise ValueError("wrong shortlist")
    return dict(
        ranking=expected,
        targets=targets,
        v1_inputs=digest(ARCHIVE / "inputs.json"),
        script=digest(Path(__file__)),
        protocol=digest(HERE / "PROTOCOL.md"),
        extra=EXTRA,
        repeats=CFG["fit_seeds"],
    )


def train(out):
    info = inputs()
    write_json(out / "inputs.json", info)
    labels, p, _ = process(NAME)
    starts = np.flatnonzero(~(labels.b | labels.withheld))
    lag = CFG["train_lag"]
    arrays = {}
    for r in range(CFG["fit_seeds"]):
        for arm in ARMS:
            with cost(out, arm, NAME, r) as used:
                if arm == "baseline":
                    base = fragments(p, starts, CFG["train_per_origin"], lag, stream(NAME, 20, r))
                    paths = base
                    used["launches"] = len(base)
                else:
                    sites = labels.starts if arm == "uniform" else info["targets"]
                    if EXTRA % len(sites):
                        raise ValueError("unequal budgets")
                    extra = fragments(p, sites, EXTRA // len(sites), lag, stream(NAME, 21, r))
                    paths = np.vstack((base, extra))
                    used["launches"] = len(extra)
                used["steps"] = used["launches"] * lag
                check_support(labels, paths)
                fit = projected(labels, moments(labels, paths), "galerkin")
                for k, value in fit.items():
                    arrays.setdefault(arm + "_" + k, []).append(value)
    np.savez_compressed(out / "operator.npz", **arrays)
    write_json(
        out / "frozen.json",
        dict(
            timestamp=datetime.now().astimezone().isoformat(),
            operator=digest(out / "operator.npz"),
            inputs=digest(out / "inputs.json"),
        ),
    )


def check_predictions(out):
    frozen = json.loads((out / "frozen.json").read_text())
    if (
        frozen["operator"] != digest(out / "operator.npz")
        or frozen["inputs"] != digest(out / "inputs.json")
        or inputs() != json.loads((out / "inputs.json").read_text())
    ):
        raise ValueError("prediction or protocol changed")


def score(out, dest):
    check_predictions(out)
    with np.load(out / "operator.npz") as z:
        model = dict(z)
    with np.load(out / "validation.npz") as z:
        ref = dict(z)
    labels, _, mu = process(NAME)
    idx = labels.starts
    scale = mu @ ref["m"]
    qs, ms, stats = panel(labels, ref)
    n = CFG["fit_seeds"]
    draws = stream(NAME, 24).multinomial(n, np.full(n, 1 / n), CFG["bootstrap_draws"]) / n
    summary, intervals, residual_table, seeds = [], [], [], []
    losses = {}
    for arm in ARMS:
        q, m = (model[f"{arm}_{key}"] for key in ("q", "m"))
        errors, _, _, start = loss(labels, q, m, ref)
        losses[arm] = errors
        for r in range(n):
            seeds.append(
                dict(
                    arm=arm,
                    repeat=r,
                    start=start[r],
                    **dict(zip(CFG["primary"], errors[r], strict=True)),
                )
            )
        qa, ma = q.mean(axis=0), m.mean(axis=0)
        for lag, sample in stats.items():
            rq, rm = residuals(labels, sample, qa, ma)
            for j, s in enumerate(idx):
                residual_table.append(
                    dict(arm=arm, index=s, lag=lag, q=rq[j], m=rm[j], m_scaled=rm[j] / scale)
                )
        arm_rows = [row for row in residual_table if row["arm"] == arm]
        checks = dict(
            q_residual=max(abs(row["q"]) for row in arm_rows),
            m_scaled_residual=max(abs(row["m_scaled"]) for row in arm_rows),
            q_shoot=np.abs(qa[idx] - qs).max(),
            m_shoot_log=log_error(ma[idx], ms).max(),
        )
        failures = [k for k, v in checks.items() if not v <= CFG["veto"][k]]
        sq = np.abs(qs - ref["q"][idx]).max()
        sm = np.max(log_error(ms, ref["m"][idx]))
        if sq > CFG["reference_limits"]["q_abs"] or sm > CFG["reference_limits"]["m_log"]:
            failures.append("uncertain_reference")
        if not all(valid(labels, a, b) for a, b in zip(q, m, strict=True)):
            failures.append("invalid")
        comparisons = [(arm, errors, list(CFG["primary"].values()))]
        if arm == "targeted":
            comparisons.append(
                ("targeted_minus_uniform", errors - losses["uniform"], [0, 0.05, 0.05])
            )
        for group, values, limits in comparisons:
            for k, column, limit in zip(CFG["primary"], values.T, limits, strict=True):
                lo, hi, top = np.quantile(draws @ column, [0.025, 0.975, 1 - 0.05 / 6])
                passed = top < limit if limit == 0 else top <= limit
                if not passed:
                    failures.append(group + "_" + k)
                intervals.append(
                    dict(
                        group=group,
                        metric=k,
                        estimate=column.mean(),
                        low95=lo,
                        high95=hi,
                        simultaneous_upper=top,
                        limit=limit,
                        passed=passed,
                    )
                )
        summary.append(
            dict(
                arm=arm,
                extra=0 if arm == "baseline" else EXTRA,
                start=start.mean(),
                exact=scale,
                reference_q=sq,
                reference_m_log=sm,
                **dict(zip(CFG["primary"], errors.mean(axis=0), strict=True)),
                **checks,
                failures="|".join(failures),
                decision=("retain_navigation_only" if failures else "support_targeting")
                if arm == "targeted"
                else "diagnostic",
            )
        )
    for name, records in (
        ("validation", summary),
        ("intervals", intervals),
        ("residuals", residual_table),
        ("seeds", seeds),
    ):
        write_table(dest / f"{name}.csv", records)


def run(out):
    out.mkdir(parents=True, exist_ok=False)
    t, c = time.perf_counter(), time.process_time()
    train(out)
    check_predictions(out)
    data = check_draws(NAME, 22, CFG["test_per_origin"], out)
    labels, p, mu = process(NAME)
    q, m = reference(labels, p)
    np.savez_compressed(out / "validation.npz", q=q, m=m, mu=mu, **data)
    with cost(out, "score"):
        score(out, out)
    files = checksums(out)
    write_json(
        out / "manifest.json",
        dict(
            finished=datetime.now().astimezone().isoformat(),
            wall_s=time.perf_counter() - t,
            cpu_s=time.process_time() - c,
            gpu_s=0,
            fee="unknown",
            python=platform.python_version(),
            numpy=np.__version__,
            bytes_before_manifest=sum((out / k).stat().st_size for k in files),
            sha256=files,
        ),
    )


def verify(out, replay):
    if checksums(out) != json.loads((out / "manifest.json").read_text())["sha256"]:
        raise ValueError("modified archive")
    with tempfile.TemporaryDirectory() as tmp:
        dest = Path(tmp)
        score(out, dest)
        compare_tables(out, dest)
        if replay:
            run(dest / "replay")
            compare_tables(out, dest / "replay")
            for f in out.glob("*.npz"):
                with np.load(f) as a, np.load(dest / "replay" / f.name) as b:
                    if set(a.files) != set(b.files):
                        raise ValueError("array keys differ")
                    for k in a:
                        np.testing.assert_allclose(a[k], b[k], atol=1e-9, rtol=1e-9)
    print("C4-003 verified", rows(out / "validation.csv")[-1])


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--out", type=Path)
    cli.add_argument("--replay", action="store_true")
    args = cli.parse_args()
    if args.out:
        run(args.out)
    verify(args.out or RESULT, args.replay)
