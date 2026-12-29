"""Independent flux and source-recycling checks on already-scored synthetic C3 v2 trials."""

import argparse
import csv
import hashlib
import io
import itertools
import json
import platform
import time
from contextlib import contextmanager
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ARCHIVE = HERE.parent / "v2/results/2026-12-29/c3-002"
MANIFEST = "d85189ee35bb39c36b919cf13adc575187d4372aeb239860e3ac4ab6bd91650c"
PROTOCOL = "e6e6976e499ec7dfc7df307573a1194fd5ed16d55e43bff428896a845c6cb297"
SEED, REPS, TEST, BOOT = 202612290303, 24, 2048, 5000
TOL = 1e-10
LIMITS = {
    "visits_tv": 0.060,
    "time_tv": 0.080,
    "edge_log": 0.160,
    "source_mfpt_log": 0.160,
    "recycle_flux_log": 0.160,
}


def check(ok, message):
    if not ok:
        raise ValueError(message)


def invariant(error):
    check(np.max(np.abs(error)) <= TOL, "balance or normalization error")


def stationary(matrix):
    """Solve the normalized left balance equations, also for a periodic chain."""
    matrix = np.asarray(matrix, float)
    check(matrix.ndim == 2 and matrix.shape[0] == matrix.shape[1] > 0, "non-square")
    check(np.all(np.isfinite(matrix) & (matrix >= 0)), "non-finite or negative transition")
    invariant(matrix.sum(1) - 1)
    n = len(matrix)
    a = np.eye(n) - matrix.T
    check(np.linalg.matrix_rank(a, tol=TOL) == n - 1, "nonunique steady state")
    a[-1] = 1
    prob = np.linalg.solve(a, np.eye(n)[-1])
    invariant(prob @ matrix - prob)
    invariant(prob.sum() - 1)
    check(prob.min() >= -TOL, "negative steady state")
    return prob


def resolve(contexts, exits, wait):
    """Natural process and zero-duration target recycling, solved at the entry level."""
    p, m = np.asarray(exits, float), np.asarray(wait, float)
    check(p.ndim == 2 and p.shape[1] >= 2 and len(p) == len(contexts), "invalid exits")
    count, n = p.shape
    expected = {
        (s, h, d, w)
        for s, h, d, w in itertools.product(range(n), range(n), (-1, 1), (0, 1))
        if s != h
    }
    check(count == len(expected) and set(map(tuple, contexts)) == expected, "invalid contexts")
    s, prev = np.asarray(contexts, dtype=int)[:, :2].T
    check(m.shape == (count,) and np.all(np.isfinite(m) & (m > 0)), "invalid mean waits")
    check(np.all(np.isfinite(p) & (p >= 0)), "invalid exit probabilities")
    check(np.all(p[np.arange(count), s] == 0), "self exit")
    invariant(p.sum(1) - 1)

    # Probability of a compatible next entry. Do not average away the origin.
    transition = p[:, s] * (s[:, None] == prev[None, :]) / 4
    nu = stationary(transition)
    total = nu @ m
    group = np.eye(n)[s].T
    visits = group @ nu
    occupied = group @ (nu * m) / total
    edge = group @ (nu[:, None] * p) / total
    check(np.all(edge[~np.eye(n, dtype=bool)] > 0), "unobserved edge")
    residual = edge.sum(1) - edge.sum(0)
    invariant(residual)
    invariant(occupied.sum() - 1)
    invariant(edge.sum(1) * total - visits)

    # Remove the last state. The injected distribution is uniform across source entries.
    transient = s != n - 1
    q = transition[np.ix_(transient, transient)]
    b = p[transient, -1]
    alpha = (s[transient] == 0).astype(float)
    alpha /= alpha.sum()
    hit = np.zeros(count)
    hit[transient] = np.linalg.solve(np.eye(len(q)) - q, m[transient])
    source = alpha @ hit[transient]
    # A different linear system yields the arrival current without using 'hit'.
    eta = stationary(q + np.outer(b, alpha))
    arrival = (eta @ b) / (eta @ m[transient])
    invariant(arrival * source - 1)
    return dict(
        visits=visits,
        occupied=occupied,
        edge=edge,
        hit=hit,
        source=source,
        recycling=arrival,
        balance_error=np.abs(residual).max(),
        reciprocal_error=abs(arrival * source - 1),
    )


def compare(contexts, forecast, observations):
    """Build empirical renewal inputs from raw exits, and direct MFPT from full paths."""
    s = np.asarray(contexts)[:, 0]
    n = int(s.max() + 1)
    wait, dest, hit = (observations[k].reshape(len(s), TEST) for k in ("wait", "dest", "hit"))
    check(np.all(np.isfinite(wait) & (wait > 0)), "invalid first wait")
    check(np.all(np.isfinite(hit)) and np.all(hit[s == n - 1] == 0), "invalid target hits")
    check(np.all(hit[s != n - 1] >= wait[s != n - 1]), "invalid prior target hit")
    empirical = np.stack([(dest == j).mean(1) for j in range(n)], axis=1)
    ref = resolve(contexts, empirical, wait.mean(1))
    pred = resolve(contexts, forecast["exit"], forecast["mean"])
    invariant(pred["hit"] - forecast["hit"])
    direct = hit[s == 0].mean()
    offdiag = ~np.eye(n, dtype=bool)
    return (
        pred,
        ref,
        dict(
            visits_tv=0.5 * np.abs(pred["visits"] - ref["visits"]).sum(),
            time_tv=0.5 * np.abs(pred["occupied"] - ref["occupied"]).sum(),
            edge_log=np.abs(np.log(pred["edge"][offdiag] / ref["edge"][offdiag])).max(),
            source_mfpt_log=abs(np.log(pred["source"] / direct)),
            recycle_flux_log=abs(np.log(pred["recycling"] * direct)),
            mfpt_pred=pred["source"],
            mfpt_direct=direct,
            mfpt_from_observed_exits=ref["source"],
            recycled_pred=pred["recycling"],
            recycled_direct=1 / direct,
            recycled_from_observed_exits=ref["recycling"],
            natural_incoming_pred=pred["edge"][:, -1].sum(),
            natural_incoming_ref=ref["edge"][:, -1].sum(),
            max_balance_error=max(pred["balance_error"], ref["balance_error"]),
            max_reciprocal_error=max(pred["reciprocal_error"], ref["reciprocal_error"]),
        ),
    )


def intervals(trials, systems):
    """Synchronized max-statistic bootstrap of mean within-trial errors."""
    rng = np.random.default_rng(SEED)
    weights, estimates, z = {}, [], []
    for case in systems:
        runs = [r for r in trials if r["system"] == case]
        check([r["repeat"] for r in runs] == list(range(REPS)), "incomplete or unordered trials")
        source = "null" if case == "outside" else case
        if source not in weights:
            weights[source] = rng.multinomial(REPS, np.full(REPS, 1 / REPS), size=BOOT) / REPS
        for metric, limit in LIMITS.items():
            x = np.asarray([row[metric] for row in runs])
            check(np.all(np.isfinite(x) & (x >= 0)), "invalid loss")
            resampled = weights[source] @ x
            mean, se = x.mean(), x.std(ddof=1) / np.sqrt(REPS)
            if se > 1e-12:
                z.append((mean - resampled) / se)
            lo, hi = np.quantile(resampled, [0.025, 0.975])
            estimates.append(
                dict(system=case, metric=metric, mean=mean, se=se, lo=lo, hi=hi, limit=limit)
            )
    critical = float(np.quantile(np.max(z, axis=0), 0.95)) if z else 0.0
    for row in estimates:
        upper = row["mean"] + critical * row["se"]
        row.update(critical=critical, upper95=upper, passed=bool(upper <= row["limit"]))
    decisions = []
    for case, data in systems.items():
        failed = [r["metric"] for r in estimates if r["system"] == case and not r["passed"]]
        if data["mode"] != "joint":
            failed.append("v2_no_clock")
        decisions.append(
            dict(
                system=case,
                original=data["mode"],
                synthetic_flux="withhold" if failed else "pass",
                failed="|".join(failed),
                valid_physical_time=False,
            )
        )
    return estimates, decisions


def sha(data):
    return hashlib.sha256(data).hexdigest()


def load(path, digest, hashes):
    raw = (ARCHIVE / path).read_bytes()
    check(sha(raw) == digest, f"changed input {path}")
    hashes[path] = digest
    if path.endswith(".json"):
        return json.loads(raw)
    with np.load(io.BytesIO(raw), allow_pickle=False) as bundle:
        fields = ("wait", "dest", "hit") if path.startswith("holdout/") else ("mean", "hit", "exit")
        return {k: bundle[k] for k in fields}


def inputs():
    hashes = {}
    manifest = load("manifest.json", MANIFEST, hashes)
    release = load("kernel.json", manifest["kernel.json"], hashes)
    check(
        release["unit"] == "synthetic_time" and release["valid_physical_time"] is False,
        "synthetic only",
    )
    freeze = load("freeze.json", release["freeze"], hashes)
    design = load("design.json", freeze["design.json"], hashes)
    check(design["reps"] == REPS and design["test"] == TEST, "incompatible trial design")
    index = load("predictions.json", freeze["predictions.json"], hashes)
    check(index["tasks"] == freeze["tasks.json"], "wrong prediction mapping")
    systems = release["systems"]
    expected = {
        f"{family}_{pattern}"
        for family in ("triple", "memory")
        for pattern in ("early", "late", "mixed", "match")
    }
    check(set(systems) == expected | {"null", "outside"}, "incomplete systems")
    ids = {k: [t["id"] for t in v["trials"]] for k, v in systems.items()}
    check(all(len(keys) == REPS for keys in ids.values()), "missing trials")
    check(ids["outside"] == ids["null"], "broken pairing")
    check(len(set(itertools.chain.from_iterable(ids.values()))) == REPS * 9, "duplicate cases")
    return hashes, manifest, systems, index["files"]


@contextmanager
def timing(costs, operation, case="", rep=""):
    start, cpu = time.perf_counter(), time.process_time()
    status = "failed"
    try:
        yield
        status = "ok"
    finally:
        costs.append(
            dict(
                op=operation,
                system=case,
                repeat=rep,
                status=status,
                wall_seconds=time.perf_counter() - start,
                process_s=time.process_time() - cpu,
                gpu_hours=0,
            )
        )


def write_table(path, rows):
    with path.open("x", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0].keys(), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def save_json(path, data):
    with path.open("x") as stream:
        json.dump(data, stream, indent=2, sort_keys=True, allow_nan=False)
        stream.write("\n")


def run(out):
    out.mkdir(parents=True, exist_ok=False)
    costs, trials, states, edges = [], [], [], []
    try:
        with timing(costs, "check_inputs"):
            hashes, manifest, systems, predictions = inputs()
            check(sha((HERE / "FLUX.md").read_bytes()) == PROTOCOL, "changed protocol")
        for case, data in systems.items():
            with timing(costs, "read_holdout", case):
                name = f"holdout/{case}.npz"
                raw = load(name, manifest[name], hashes)
                ctx = data["contexts"]
                check(
                    all(a.shape == (REPS, TEST * len(ctx)) for a in raw.values()),
                    "incomplete observations",
                )
            for rep, trial in enumerate(data["trials"]):
                with timing(costs, "evaluate", case, rep):
                    name = trial["id"] + "_learned.npz"
                    fit = load("predictions/" + name, predictions[name], hashes)
                    y, ref, stats = compare(ctx, fit, {k: v[rep] for k, v in raw.items()})
                    info = dict(system=case, repeat=rep, id=trial["id"])
                    trials.append(dict(**info, **stats))
                    n = len(y["visits"])
                    for i in range(n):
                        states.append(
                            dict(
                                **info,
                                state=i,
                                visits_pred=y["visits"][i],
                                visits_ref=ref["visits"][i],
                                time_pred=y["occupied"][i],
                                time_ref=ref["occupied"][i],
                            )
                        )
                        for j in range(n):
                            if i != j:
                                edges.append(
                                    dict(
                                        **info,
                                        state=i,
                                        dest=j,
                                        flux_pred=y["edge"][i, j],
                                        flux_ref=ref["edge"][i, j],
                                    )
                                )
        with timing(costs, "bootstrap_and_write"):
            scores, decisions = intervals(trials, systems)
            for key, rows in (
                ("trials", trials),
                ("states", states),
                ("edges", edges),
                ("scores", scores),
                ("decisions", decisions),
            ):
                write_table(out / f"{key}.csv", rows)
            save_json(
                out / "inputs.json",
                dict(
                    archive=str(ARCHIVE.relative_to(HERE.parent)),
                    files_sha256=hashes,
                    protocol_sha256=PROTOCOL,
                    code_sha256=sha(Path(__file__).read_bytes()),
                    python=platform.python_version(),
                    numpy=np.__version__,
                    platform=platform.platform(),
                    seed=SEED,
                    reps=REPS,
                    bootstrap=BOOT,
                    unit="synthetic_time",
                    valid_physical_time=False,
                ),
            )
    finally:
        write_table(out / "costs.csv", costs)
    save_json(
        out / "manifest.json",
        {p.name: sha(p.read_bytes()) for p in out.iterdir() if p.is_file()},
    )
    print((out / "decisions.csv").read_text())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    run(parser.parse_args().directory)
