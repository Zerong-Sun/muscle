"""Judge frozen coordinates via B3's documented interface, with one observation per case."""

import argparse
import json
from importlib import import_module
from math import comb
from pathlib import Path
from tempfile import TemporaryDirectory
from time import perf_counter, process_time

import numpy as np

from .predict import B3, HERE, ID, METHODS, SUITES, cases, current, panel

ORIGINAL = panel.HERE / "endpoints/2026-12-29-D1-B01"
BATCHES = {**{s: (s,) for s in SUITES}, "new7": ("replication", "midrange"), "all": tuple(SUITES)}


def exact(hits, n):
    """Two-sided 95% Clopper-Pearson limits by exact binomial tail inversion."""
    if not 0 <= hits <= n or n <= 0:
        raise ValueError("Invalid number of cases")

    def high(k):
        if k == n:
            return 1.0
        lo, hi = 0.0, 1.0
        for _ in range(60):
            p = (lo + hi) / 2
            cdf = sum(comb(n, i) * p**i * (1 - p) ** (n - i) for i in range(k + 1))
            if cdf > 0.025:
                lo = p
            else:
                hi = p
        return (lo + hi) / 2

    return 1 - high(n - hits), high(hits)


def valid_geometry(x):
    if x.ndim != 3 or x.shape[-1] != 3 or len(x) != 32 or not np.isfinite(x).all():
        raise ValueError("Invalid prediction shape or values")
    bonds = np.linalg.norm(np.diff(x, axis=1), axis=-1)
    i, j = np.triu_indices(x.shape[1], 2)
    return (
        (bonds.min(1) >= 0.27)
        & (bonds.max(1) <= 0.46)
        & (np.linalg.norm(x[:, i] - x[:, j], axis=-1).min(1) > 0.25)
    )


def check_inputs(out):
    meta = json.loads((out / "freeze.json").read_text())
    panel.check(out, meta["files"])
    if current() != meta["inputs"]:
        raise ValueError("Prediction inputs or scripts changed")
    previous = json.loads((ORIGINAL / "freeze.json").read_text())
    panel.check(ORIGINAL, previous["files"])
    return dict(
        code=panel.sha(Path(__file__)),
        freeze=panel.sha(out / "freeze.json"),
        original=panel.sha(ORIGINAL / "freeze.json"),
        judges={
            s: {name: panel.sha(B3 / s / name) for name in ("judge.py", "seal.sha256")}
            for s in SUITES
        },
    )


def judge_arrays(out):
    jobs = panel.read(out / "jobs.csv")
    rows, times = [], []
    with np.load(out / "predictions.npz") as arrays, np.load(ORIGINAL / "predictions.npz") as old:
        if len(jobs) != len(arrays.files):
            raise ValueError("Missing job")
        for suite, q in cases():
            judge = import_module(f"molecular_dynamics.database.frontier.b3.v1.{suite}.judge").judge
            for arm in panel.ARMS:
                for seed in panel.SEEDS:
                    for method in METHODS:
                        t, c = perf_counter(), process_time()
                        key = f"{q}__{method}__{arm}__{seed}"
                        x = arrays[key]
                        if suite == "panel" and method == "independent":
                            np.testing.assert_array_equal(x, old[f"{q}__{arm}__{seed}"])
                        valid = valid_geometry(x.astype(float))
                        kind, match, rmsd = judge(q, x.astype(float))
                        if kind not in ("positive", "control"):
                            raise ValueError(f"Case type unsupported: {kind}")
                        event = match if kind == "positive" else ~match
                        tag = dict(suite=suite, case=q, arm=arm, seed=seed, method=method)
                        if any(str(val) != jobs[len(rows)][k] for k, val in tag.items()):
                            raise ValueError("Job order or key mismatch")
                        rows.append(
                            dict(
                                **tag,
                                kind=kind,
                                frames=len(x),
                                valid=int(valid.sum()),
                                events=int((valid & event).sum()),
                                invalid_events=int((~valid & event).sum()),
                                best_rmsd_nm=rmsd.min(),
                                best_valid_rmsd_nm=rmsd[valid].min() if valid.any() else None,
                            )
                        )
                        times.append(
                            dict(**tag, wall_s=perf_counter() - t, cpu_s=process_time() - c)
                        )
    if len(jobs) != len(rows):
        raise ValueError("Unexpected jobs")
    return rows, times


def aggregate(rows):
    cases_table, rates = [], []
    for suite, q in cases():
        for method in METHODS:
            for arm in panel.ARMS:
                group = [
                    r for r in rows if r["case"] == q and r["method"] == method and r["arm"] == arm
                ]
                if (
                    tuple(r["seed"] for r in group) != panel.SEEDS
                    or len({r["kind"] for r in group}) != 1
                ):
                    raise ValueError("Missing or inconsistent seed records")
                counts = {k: sum(r[k] for r in group) for k in ("frames", "valid", "events")}
                best = [r["best_valid_rmsd_nm"] for r in group if r["valid"]]
                cases_table.append(
                    dict(
                        suite=suite,
                        case=q,
                        method=method,
                        arm=arm,
                        kind=group[0]["kind"],
                        **counts,
                        event=int(counts["events"] > 0),
                        seeds_with_event=sum(r["events"] > 0 for r in group),
                        best_valid_rmsd_nm=min(best, default=None),
                    )
                )
    for batch, suites in BATCHES.items():
        for method in METHODS:
            for arm in panel.ARMS:
                for kind in ("positive", "control"):
                    block = [
                        r
                        for r in cases_table
                        if r["suite"] in suites
                        and (r["method"], r["arm"], r["kind"]) == (method, arm, kind)
                    ]
                    total = len(block)
                    if not total:
                        continue
                    hits = sum(r["event"] for r in block)
                    lo, hi = exact(hits, total)
                    counts = {k: sum(r[k] for r in block) for k in ("frames", "valid", "events")}
                    rates.append(
                        dict(
                            batch=batch,
                            method=method,
                            arm=arm,
                            kind=kind,
                            case_events=hits,
                            cases=total,
                            fraction=hits / total,
                            lo95=lo,
                            hi95=hi,
                            **counts,
                        )
                    )
    return cases_table, rates


def write(out, dest):
    rows, times = judge_arrays(out)
    detail, rates = aggregate(rows)
    for file, table in [("scores.csv", rows), ("cases.csv", detail), ("rates.csv", rates)]:
        panel.table(dest / file, table)
    return times


def main(out, verify):
    t, c = perf_counter(), process_time()
    source = check_inputs(out)
    if verify:
        proof = json.loads((out / "receipt.json").read_text())
        if proof["source"] != source:
            raise ValueError("Evaluation source changed")
        panel.check(out, proof["files"])
        with TemporaryDirectory() as td:
            dest = Path(td)
            write(out, dest)
            panel.check(dest, {k: v for k, v in proof["files"].items() if k != "scoring_costs.csv"})
        print("Verified panel replay and every frozen anonymous endpoint assessment")
    else:
        times = write(out, out)
        panel.table(out / "scoring_costs.csv", times)
        files = {
            k: panel.sha(out / k)
            for k in ("scores.csv", "cases.csv", "rates.csv", "scoring_costs.csv")
        }
        if source != check_inputs(out):
            raise ValueError("Input changed during scoring")
        panel.dump(
            out / "receipt.json",
            dict(source=source, files=files, wall_s=perf_counter() - t, cpu_s=process_time() - c),
        )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("out", type=Path, nargs="?", default=HERE / ID)
    p.add_argument("--verify", action="store_true")
    options = p.parse_args()
    main(options.out, options.verify)
