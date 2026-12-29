"""Stage 2. Verify the freeze, generate new launches, score saved predictions only."""

import json
import sys
from pathlib import Path

import benchmark
import numpy as np
from kernel import occupancy
from protocol import (
    ARMS,
    BOOT,
    CURVE,
    CUT,
    EXIT_KEYS,
    LAGS,
    LIMITS,
    N_TEST,
    REPEATS,
    SYSTEMS,
    UNIT,
    VERSION,
    contexts,
    losses,
    rng,
    tv,
)
from samples import empirical, launches
from storage import HERE, save_json, sha, table, timer


def check_freeze(out):
    lock = json.loads((out / "freeze.json").read_text())
    for base, group in [(out, "files"), (HERE, "code")]:
        for name, digest in lock[group].items():
            if sha(base / name) != digest:
                raise ValueError(f"frozen file changed: {name}")
    for case in SYSTEMS:
        if f"{case}_frozen.npz" not in lock["files"]:
            raise ValueError("missing frozen predictions")


def markov_gap(lag):
    n = lag.shape[-1]
    matrix = lag.reshape(n, -1, len(LAGS), n).mean(1)
    t, direct = matrix[:, LAGS.index(2)], matrix[:, LAGS.index(4)]
    return tv(t @ t, direct).max()


def controls(case, run, raw, ref, model, train):
    n = SYSTEMS[case]
    c = len(contexts(n))
    r = rng(case, run, 6)
    x = raw["snapshots"]
    shuffled = r.permuted(x, axis=1)
    if not np.array_equal(np.sort(x, axis=1), np.sort(shuffled, axis=1)):
        raise AssertionError("shuffle changed the per-path state histogram")
    remixed = dict(raw, wait=r.permuted(raw["wait"].reshape(c, -1), axis=1).ravel())
    other = empirical(case, remixed)
    if any(not np.array_equal(other[key], ref[key]) for key in ("exit", "survival")):
        raise AssertionError("shuffle changed a marginal")
    j, k = train["dest"][run], train["known"][run]
    m = model["mean"][run, ARMS.index("history")]
    a, b = model["ablation"][run]
    return dict(
        system=case,
        repeat=run,
        known=k.sum(),
        censored=((j < 0) & k).sum(),
        unknown=(~k).sum(),
        correctly_fitted_wait=m.mean(),
        drop_censored_wait=a.mean(),
        reset_unknown_wait=b.mean(),
        drop_relative_mae=np.mean(np.abs(a / m - 1)),
        reset_relative_mae=np.mean(np.abs(b / m - 1)),
        hidden_wait=ref["mean"].mean(),
        ck_tv=markov_gap(ref["lag"]),
        shuffled_lag_tv=tv(occupancy(shuffled, c, n), ref["lag"]).max(),
        shuffled_joint=np.abs(other["early"] - ref["early"]).max(),
        shuffled_corr=(np.abs(other["corr"] - ref["corr"]).max() if n > 2 else np.nan),
    )


def evaluate(case, run, model, ref, raw, forecasts):
    y = {k: v[run, model] for k, v in forecasts.items() if k != "ablation"}
    t = raw["wait"].reshape(-1, N_TEST)
    lo, hi = y["interval"].T[:, :, None]
    coverage = ((t >= lo) & (t <= hi)).mean(1)
    metrics = losses(y, ref)
    metrics["ck_tv"] = (
        max(markov_gap(y["lag"]), markov_gap(ref["lag"]))
        if ARMS[model] in ("ctmc", "fast")
        else np.nan
    )
    metrics["coverage_error"] = np.abs(coverage - 0.95).max()
    for key, value in metrics.items():
        optional = (key == "corr" and SYSTEMS[case] == 2) or (
            key == "ck_tv" and ARMS[model] not in ("ctmc", "fast")
        )
        if not optional and not np.isfinite(value):
            raise ValueError(f"unresolved metric {key}")
    return metrics, coverage


def interval(x):
    """Pointwise 95% t interval for the mean across 24 independent repeats."""
    avg = np.mean(x)
    radius = 2.068658 * np.std(x, ddof=1) / np.sqrt(REPEATS)
    return avg, avg - radius, avg + radius


def estimate(prefix, values):
    mid, low, high = interval(values)
    return {prefix: mid, prefix + "_lo": low, prefix + "_hi": high}


def details(case, forecasts, references, coverage, rows):
    n = SYSTEMS[case]
    ctx = contexts(n)
    means, hits = benchmark.exact(benchmark.rates(case, ctx), ctx, n - 1)
    ref = {k: np.stack([r[k] for r in references]) for k in references[0]}
    for idx, (s, p, d, w) in enumerate(ctx):
        for m, model in enumerate(ARMS):
            entry = dict(
                system=case, model=model, entry=idx, state=s, previous=p, direction=d, water=w
            )
            pred = {k: v[:, m, idx] for k, v in forecasts.items() if k != "ablation"}
            truth = {k: v[:, idx] for k, v in ref.items()}
            j = (s + 1) % n
            rows["entries"].append(
                dict(
                    **entry,
                    forward=j,
                    mean_exact=means[idx],
                    mfpt_exact=hits[idx],
                    **estimate("mean_pred", pred["mean"]),
                    **estimate("mean_ref", truth["mean"]),
                    **estimate("mfpt_pred", pred["hit"]),
                    **estimate("mfpt_ref", truth["hit"]),
                    **estimate("exit_pred", pred["exit"][:, j]),
                    **estimate("exit_ref", truth["exit"][:, j]),
                    **estimate("early_pred", pred["early"][:, j]),
                    **estimate("early_ref", truth["early"][:, j]),
                    **estimate("corr_pred", pred["corr"]),
                    **estimate("corr_ref", truth["corr"]),
                    **estimate("covered", coverage[:, m, idx]),
                )
            )
            for t, lag in enumerate(CURVE):
                rows["survival"].append(
                    dict(
                        **entry,
                        time=lag,
                        **estimate("pred", pred["survival"][:, t]),
                        **estimate("heldout", truth["survival"][:, t]),
                    )
                )
            for t, lag in enumerate(LAGS):
                rows["lags"].append(
                    dict(
                        **entry,
                        time=lag,
                        **estimate("tv", tv(pred["lag"][:, t], truth["lag"][:, t])),
                        **{
                            f"pred_{k}": pred["lag"][:, t, k].mean() if k < n else None
                            for k in range(3)
                        },
                        **{
                            f"ref_{k}": truth["lag"][:, t, k].mean() if k < n else None
                            for k in range(3)
                        },
                    )
                )


def simultaneous(errors):
    """Max standardized bootstrap error, paired across methods and metrics."""
    samples = []
    for case, data in errors.items():
        r = rng(case, 0, 5)
        weights = r.multinomial(REPEATS, np.full(REPEATS, 1 / REPEATS), size=BOOT) / REPEATS
        for m, model in enumerate(ARMS):
            for k, metric in enumerate(LIMITS):
                x = data[:, m, k]
                if np.isnan(x).all():
                    continue
                delta = x - data[:, 0, k]
                samples.append((case, model, metric, x, delta, weights @ x, weights @ delta))
    x = np.stack([a[3] for a in samples])
    boot = np.stack([a[5] for a in samples])
    se = x.std(axis=1, ddof=1) / np.sqrt(REPEATS)
    usable = se > 1e-14
    pivot = (x.mean(1, keepdims=True) - boot)[usable] / se[usable, None]
    critical = np.quantile(pivot.max(0), 0.95)
    rows = []
    for i, (case, model, key, values, diff, b, diff_b) in enumerate(samples):
        low, high = np.quantile(b, [0.025, 0.975])
        dlo, dhi = np.quantile(diff_b, [0.025, 0.975])
        upper = values.mean() + critical * se[i]
        rows.append(
            dict(
                system=case,
                model=model,
                metric=key,
                mean=values.mean(),
                low=low,
                high=high,
                upper95=upper,
                limit=LIMITS[key],
                passed=upper <= LIMITS[key],
                paired_minus_ctmc=diff.mean(),
                paired_lo=dlo,
                paired_hi=dhi,
            )
        )
    return rows


def decision(failures):
    if any(k in EXIT_KEYS for k in failures):
        return "abstain"
    return "exit_only" if failures else "joint"


def release(out, rows):
    kernels, gates = {}, []
    for case, n in SYSTEMS.items():
        doc = dict(contexts=contexts(n), default=None, models={})
        with np.load(out / f"{case}_frozen.npz") as f:
            rates, exits = f["rates"], f["exit"]
        for i, name in enumerate(ARMS):
            checks = [r for r in rows if r["system"] == case and r["model"] == name]
            failed = [r["metric"] for r in checks if not r["passed"]]
            mode = decision(failed)
            if doc["default"] is None and mode == "joint" and name != "fast":
                doc["default"] = name
            # No rejected clock parameters in the deliverable. Frozen diagnostics are separate.
            entry = dict(mode=mode, failed=failed)
            if mode == "joint":
                entry["rates"] = rates[:, i].tolist()
            elif mode == "exit_only":
                entry["exit"] = exits[:, i].tolist()
            doc["models"][name] = entry
            gates.append(
                dict(
                    system=case,
                    model=name,
                    decision=mode,
                    checks=len(checks),
                    failed="|".join(failed),
                    default=doc["default"] == name,
                )
            )
        kernels[case] = doc
    table(out / "decisions.csv", gates)
    save_json(
        out / "kernel.json",
        dict(
            schema=VERSION,
            unit=UNIT,
            cut=CUT,
            repeats=REPEATS,
            freeze=sha(out / "freeze.json"),
            valid_physical_time=False,
            new_entry="previous=origin, independent fair direction and water",
            systems=kernels,
        ),
    )


def score(out):
    if (out / "kernel.json").exists():
        raise FileExistsError("use a fresh run directory")
    with timer(out, "verify_freeze"):
        check_freeze(out)
    rows = {name: [] for name in ("trials", "controls", "entries", "survival", "lags")}
    errors = {}
    for case in SYSTEMS:
        with timer(out, "read_frozen", case):
            with np.load(out / f"{case}_frozen.npz") as f:
                forecasts = dict(f)
            with np.load(out / f"{case}_train.npz") as f:
                train = dict(f)
        results = np.empty((REPEATS, len(ARMS), len(LIMITS)))
        refs, raw_runs, covers = [], [], []
        for run in range(REPEATS):
            with timer(out, "heldout_launch", case, run):
                raw = launches(case, run)
                raw_runs.append(raw)
                ref = empirical(case, raw)
                refs.append(ref)
            with timer(out, "score_and_controls", case, run):
                rows["controls"].append(controls(case, run, raw, ref, forecasts, train))
                run_covers = []
                for m, name in enumerate(ARMS):
                    metrics, cov = evaluate(case, run, m, ref, raw, forecasts)
                    run_covers.append(cov)
                    results[run, m] = [metrics[k] for k in LIMITS]
                    rows["trials"].append(
                        dict(system=case, repeat=run, model=name, coverage=cov.mean(), **metrics)
                    )
                covers.append(run_covers)
        errors[case] = results
        with timer(out, "archive_and_intervals", case):
            np.savez_compressed(
                out / f"{case}_heldout.npz",
                **{k: np.stack([x[k] for x in raw_runs]) for k in raw_runs[0]},
            )
            details(case, forecasts, refs, np.array(covers), rows)
    with timer(out, "bootstrap_and_release"):
        rows["scores"] = simultaneous(errors)
        for name, content in rows.items():
            table(out / f"{name}.csv", content)
        release(out, rows["scores"])
    save_json(out / "manifest.json", {p.name: sha(p) for p in sorted(out.iterdir())})
    print((out / "decisions.csv").read_text())


if __name__ == "__main__":
    score(Path(sys.argv[1]))
