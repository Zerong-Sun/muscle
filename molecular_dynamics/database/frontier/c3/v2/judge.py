"""Stage 3. Freeze the informed comparator, then score only serialized forecasts."""

import json
import sys
from pathlib import Path

import numpy as np
import reference
from blind import observed, predict
from design import (
    ARMS,
    BOOT,
    HERE,
    LAGS,
    LIMITS,
    REPS,
    TEST,
    TIMES,
    UNIT,
    VERSION,
    contexts,
)
from measure import evaluate, reference_stats, tv
from panel import CASES, TWIN, labels, source_files, stream, truth

from archive import save_json, sha, table, timer


def load(path):
    return json.loads(path.read_text())


def inspect(out):
    lock = load(out / "freeze.json")
    if set(lock) != {"tasks.json", "design.json", "private.json", "predictions.json"}:
        raise ValueError("incomplete freeze")
    for name, digest in lock.items():
        if sha(out / name) != digest:
            raise ValueError(f"modified file: {name}")
    code = load(out / "design.json")["sources"]
    if {str(p.relative_to(HERE)): sha(p) for p in source_files()} != code:
        raise ValueError("changed protocol or code")
    tasks, private = load(out / "tasks.json"), load(out / "private.json")
    index = load(out / "predictions.json")
    if index["tasks"] != lock["tasks.json"] or tasks.keys() != private.keys():
        raise ValueError("input mismatch")
    slots = {(v["case"], v["repeat"]) for v in private.values()}
    if len(slots) != len(tasks) or slots != {(case, r) for case in CASES for r in range(REPS)}:
        raise ValueError("incomplete or duplicated draw")
    expected = {f"{key}_{arm}.npz" for key in tasks for arm in ARMS[:2]}
    if set(index["files"]) != expected:
        raise ValueError("incomplete prediction set")
    for name, digest in index["files"].items():
        if sha(out / "predictions" / name) != digest:
            raise ValueError("changed frozen prediction")
    for key, task in tasks.items():
        if sha(out / "train" / f"{key}.npz") != task["sha256"]:
            raise ValueError("changed observations")
    return tasks, private


def oracle(out, tasks, private):
    dest = out / "oracle"
    dest.mkdir()
    files = {}
    for key, info in private.items():
        with timer(out, "informed_comparator", key):
            task = tasks[key]
            risk = observed(out / "train" / f"{key}.npz", task)
            known = risk.at(info["truth"], "oracle")
            values = predict(known, contexts(task["n"]), task["seed"])
            path = dest / f"{key}.npz"
            np.savez_compressed(path, **values)
            files[path.name] = sha(path)
    save_json(out / "oracle.json", files)


def intervals(trials):
    """Max-t bootstrap for predictive errors, never for a change point location."""
    stats = []
    bank = {}
    for case in CASES + (TWIN,):
        group = "null" if case == TWIN else case
        if group not in bank:
            gen = stream(group, 0, 5)
            bank[group] = gen.multinomial(REPS, np.full(REPS, 1 / REPS), size=BOOT) / REPS
        weights = bank[group]
        arms = ARMS[:2] if case == TWIN else ARMS
        for name, limit in LIMITS.items():
            runs = {
                arm: np.array(
                    [v[name] for v in trials if v["system"] == case and v["model"] == arm]
                )
                for arm in arms
            }
            for arm, x in runs.items():
                if len(x) != REPS:
                    raise ValueError("missing repeat")
                if np.isnan(x).all():
                    continue
                if not np.isfinite(x).all():
                    raise ValueError("non-finite losses")
                stats.append((case, arm, name, limit, x, weights @ x, runs, weights))
    z = []
    for _, _, _, _, x, b, _, _ in stats:
        se = x.std(ddof=1) / np.sqrt(REPS)
        if se > 1e-12:
            z.append((x.mean() - b) / se)
    critical = np.quantile(np.max(z, axis=0), 0.95)
    rows = []
    for case, arm, name, limit, x, b, runs, w in stats:
        low, high = np.quantile(b, [0.025, 0.975])
        upper = x.mean() + critical * x.std(ddof=1) / np.sqrt(REPS)
        row = dict(
            system=case,
            model=arm,
            metric=name,
            mean=x.mean(),
            lo=low,
            hi=high,
            upper95=upper,
            limit=limit,
            passed=bool(upper <= limit),
        )
        for ref in ("fixed", "oracle"):
            diff = x - runs[ref] if ref in runs else np.full(REPS, np.nan)
            lo, hi = np.quantile(w @ diff, [0.025, 0.975])
            row.update({f"minus_{ref}": diff.mean(), f"{ref}_lo": lo, f"{ref}_hi": hi})
        rows.append(row)
    return rows


def choose(failures):
    if {"exit_tv", "history_gap"}.intersection(failures):
        return "abstain"
    return "exit_only" if failures else "joint"


def release(out, scores, fitted):
    decisions = []
    doc = dict(
        schema=VERSION,
        unit=UNIT,
        valid_physical_time=False,
        freeze=sha(out / "freeze.json"),
        age_max=10,
        systems={},
    )
    for case in (*CASES, TWIN):
        for arm in ARMS[:2] if case == TWIN else ARMS:
            checked = [x for x in scores if x["system"] == case and x["model"] == arm]
            if len(checked) != len(LIMITS) - 1:
                raise ValueError("incomplete gate")
            failures = [r["metric"] for r in checked if not r["passed"]]
            mode = choose(failures)
            decisions.append(
                dict(
                    system=case,
                    model=arm,
                    decision=mode,
                    failed="|".join(failures),
                    checks=len(checked),
                )
            )
            if arm != "learned":
                continue
            # Trials can have different true laws. A caller must select a specific trial.
            group = dict(mode=mode, failures=failures, trials=[])
            for key, cuts, rates, exit_prob in fitted[case]:
                t = dict(id=key)
                if mode == "joint":
                    t.update(cuts=cuts.tolist(), rates=rates.tolist())
                elif mode == "exit_only":
                    t.update(exit=exit_prob.tolist())
                group["trials"].append(t)
            group["contexts"] = contexts(rates.shape[-1])
            doc["systems"][case] = group
    table(out / "decisions.csv", decisions)
    save_json(out / "kernel.json", doc)


def details(case, models, refs, cover, output):
    n = refs[0]["exit"].shape[1]
    ctx = contexts(n)
    for name, forecasts in models.items():

        def average(items, key):
            return np.mean([x[key] for x in items], axis=0)

        p = {k: average(forecasts, k) for k in refs[0]}
        q = {k: average(refs, k) for k in refs[0]}
        c = np.mean(cover[name], axis=0)
        for k, (s, previous, d, w) in enumerate(ctx):
            info = dict(
                system=case, model=name, entry=k, state=s, previous=previous, direction=d, water=w
            )
            j = (s + 1) % n
            output["entries"].append(
                dict(
                    **info,
                    forward=j,
                    exit_pred=p["exit"][k, j],
                    exit_ref=q["exit"][k, j],
                    wait_pred=p["mean"][k],
                    wait_ref=q["mean"][k],
                    mfpt_pred=p["hit"][k],
                    mfpt_ref=q["hit"][k],
                    corr_pred=p["corr"][k],
                    corr_ref=q["corr"][k],
                    coverage=c[k],
                )
            )
            for h, time in enumerate(TIMES):
                output["survival"].append(
                    dict(**info, time=time, pred=p["survival"][k, h], heldout=q["survival"][k, h])
                )
        for col, lag in enumerate(LAGS):
            loss = np.array(
                [
                    tv(pred["lag"][:, col], ref["lag"][:, col]).max()
                    for pred, ref in zip(forecasts, refs, strict=True)
                ]
            )
            output["lags"].append(
                dict(
                    system=case,
                    model=name,
                    lag=lag,
                    mean_worst_tv=loss.mean(),
                    max_trial_tv=loss.max(),
                )
            )


def score_case(case, out, keys, oracle_hashes, rows):
    arms = ARMS[:2] if case == TWIN else ARMS
    models = {arm: [] for arm in arms}
    cover = {arm: [] for arm in arms}
    refs, chosen, raws = [], [], []
    for rep, key in enumerate(keys):
        with timer(out, "load_predictions", case, rep):
            for arm in arms:
                if arm == "oracle":
                    file = out / "oracle" / f"{key}.npz"
                    if sha(file) != oracle_hashes[file.name]:
                        raise ValueError("informed comparator modified")
                else:
                    file = out / "predictions" / f"{key}_{arm}.npz"
                with np.load(file) as data:
                    models[arm].append(dict(data))
            blind = models["learned"][-1]
            chosen.append((key, blind["cuts"], blind["rates"], blind["exit"]))
        with timer(out, "independent_holdout", case, rep):
            ctx, hazards, cuts = truth(case, rep)
            raw = reference.holdout(
                stream(case, rep, 4), hazards, labels(cuts, ctx), ctx, TEST, LAGS
            )
            ref = reference_stats(raw, ctx)
            refs.append(ref)
            raws.append(raw)
        with timer(out, "evaluate", case, rep):
            with np.load(out / "train" / f"{key}.npz") as packet:
                k, j = packet["known"], packet["dest"]
            for state, point in enumerate(cuts):
                mask = np.array(ctx)[:, 0] == state
                est = blind["cuts"][mask]
                if np.ptp(est) != 0:
                    raise ValueError("inconsistent cuts within state")
                error = est[0] - point if point and est[0] else None
                rows["cuts"].append(
                    dict(
                        system=case,
                        repeat=rep,
                        id=key,
                        state=state,
                        kind=str(blind["kind"]),
                        truth=point or None,
                        estimated=est[0] or None,
                        error=error,
                        abs_error=abs(error) if error is not None else None,
                        shared_gain=blind["gains"][0],
                        separate_gain=blind["gains"][1],
                        known=k[mask].sum(),
                        right=((j[mask] < 0) & k[mask]).sum(),
                        excluded=(~k[mask]).sum(),
                    )
                )
            for arm in arms:
                y = models[arm][-1]
                losses, cov = evaluate(y, ref, raw)
                cover[arm].append(cov)
                rows["trials"].append(
                    dict(system=case, repeat=rep, id=key, model=arm, coverage=cov.mean(), **losses)
                )
    with timer(out, "archive_and_describe", case):
        np.savez_compressed(
            out / "holdout" / f"{case}.npz", **{k: np.stack([x[k] for x in raws]) for k in raws[0]}
        )
        details(case, models, refs, cover, rows)
    return chosen


def judge(out):
    with timer(out, "verify_training_freeze"):
        tasks, private = inspect(out)
    oracle(out, tasks, private)
    print("informed comparator frozen", sha(out / "oracle.json"), flush=True)
    (out / "holdout").mkdir()
    hashes = load(out / "oracle.json")
    rows = {k: [] for k in ("cuts", "trials", "entries", "survival", "lags")}
    fitted = {}
    keys = {(v["case"], v["repeat"]): k for k, v in private.items()}
    for case in CASES + (TWIN,):
        use = "null" if case == TWIN else case
        ids = [keys[use, i] for i in range(REPS)]
        fitted[case] = score_case(case, out, ids, hashes, rows)
    with timer(out, "bootstrap_release"):
        rows["scores"] = intervals(rows["trials"])
        for name, data in rows.items():
            table(out / f"{name}.csv", data)
        release(out, rows["scores"], fitted)
    save_json(
        out / "manifest.json",
        {str(p.relative_to(out)): sha(p) for p in sorted(out.rglob("*")) if p.is_file()},
    )
    print((out / "decisions.csv").read_text(), flush=True)


if __name__ == "__main__":
    judge(Path(sys.argv[1]))
