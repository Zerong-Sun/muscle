"""Supplementary confirmation-sensitivity study, new seeds only. No physical label release."""

import argparse
import csv
import hashlib
import json
import time
from datetime import datetime
from pathlib import Path

import estimate
import fixtures_ci
import numpy as np
import run_ci
import stats_ci

BASE = Path(__file__).resolve().parent
ARCHIVE = BASE / "results/2026-12-29/I02-test"
MD = estimate.V1 / "results/2026-12-29/03-md"
SEED = 369881
PANELS = 200
MIN_RATIO = 0.5
MAX_SPURIOUS = 0.05
MIN_RETAINED = 0.9


def check(q):
    cfg = estimate.CFG
    spec = cfg["primary"]
    # Hold both the coordinate and the buffer fixed. Only vary required core persistence.
    _, _, three, report = estimate.experiment.measure(q, True, spec, cfg)
    _, _, one, _ = estimate.experiment.measure(q, True, spec | {"span": 0}, cfg)
    pairs = [(x["dwell"], y["dwell"]) for x, y in zip(one, three, strict=True)]
    ratios = [min(x, y) / max(x, y) if x and y else None for x, y in pairs]
    stable = all(r is not None and r >= MIN_RATIO for r in ratios)
    return dict(
        primary=report["passed"],
        stable=stable,
        retained=stable and report["passed"],
        one_0=pairs[0][0],
        three_0=pairs[0][1],
        one_1=pairs[1][0],
        three_1=pairs[1][1],
        ratio_0=ratios[0],
        ratio_1=ratios[1],
    )


def create(dest):
    start, cpu = time.perf_counter(), time.process_time()
    dest.mkdir(parents=True, exist_ok=False)
    cfg = json.loads((BASE / "protocol.json").read_text())
    previous = json.loads((ARCHIVE / "lock.json").read_text())
    if previous["versions"] != run_ci.versions() or SEED in (cfg["dev_seed"], cfg["test_seed"]):
        raise ValueError("Changed scenario or seed")
    lock = dict(
        stamp=datetime.now().astimezone().isoformat(),
        versions=run_ci.versions(),
        guard=run_ci.digest(Path(__file__)),
        seed=SEED,
        panels=PANELS,
        min_ratio=MIN_RATIO,
        memory_max=MAX_SPURIOUS,
        standard_min=MIN_RETAINED,
    )
    run_ci.write_json(dest / "lock.json", lock)
    rows, costs = [], []
    for idx, (name, spec) in enumerate(cfg["scenarios"].items()):
        for j in range(PANELS):
            before_ticks, before_cpu = time.perf_counter(), time.process_time()
            seed = SEED * 100000 + idx * 1000 + j
            q = fixtures_ci.observations(seed, spec)
            rows.append(
                dict(
                    group=name,
                    seed=seed,
                    digest=hashlib.sha256(q.tobytes()).hexdigest(),
                    **check(q),
                )
            )
            costs.append(
                dict(
                    group=name,
                    seed=seed,
                    wall_s=time.perf_counter() - before_ticks,
                    cpu_s=time.process_time() - before_cpu,
                )
            )
    run_ci.table(dest / "predictions.csv", rows)
    run_ci.write_json(
        dest / "freeze.json", {f: run_ci.digest(dest / f) for f in ("lock.json", "predictions.csv")}
    )
    score(dest, cfg)
    md_lock = json.loads((MD / "freeze.json").read_text())["files"]
    if any(run_ci.digest(MD / f) != md_lock[f] for f in ("projections.npz", "summary.csv")):
        raise ValueError("Changed B1 release")
    measured = []
    with np.load(MD / "projections.npz") as z, (MD / "summary.csv").open() as f:
        for row in csv.DictReader(f):
            before_ticks, before_cpu = time.perf_counter(), time.process_time()
            panel = row["case"]
            output = check(z[panel + "_q"])
            if output["primary"] != (row["primary_failures"] == ""):
                raise ValueError("Mismatched B1 primary")
            measured.append(dict(case=panel, **output, decision=row["decision"], valid_time=False))
            costs.append(
                dict(
                    group=panel,
                    seed=None,
                    wall_s=time.perf_counter() - before_ticks,
                    cpu_s=time.process_time() - before_cpu,
                )
            )
    run_ci.table(dest / "md.csv", measured)
    run_ci.table(dest / "costs.csv", costs)
    run_ci.write_json(
        dest / "audit.json",
        dict(
            files={p.name: run_ci.digest(p) for p in sorted(dest.iterdir())},
            md_source=run_ci.digest(MD / "freeze.json"),
            gpu_hours=0,
            wall_s=time.perf_counter() - start,
            cpu_s=time.process_time() - cpu,
        ),
    )


def score(dest, cfg):
    freeze = json.loads((dest / "freeze.json").read_text())
    if any(run_ci.digest(dest / p) != h for p, h in freeze.items()):
        raise ValueError("Changed prediction")
    with (dest / "predictions.csv").open() as f:
        data = list(csv.DictReader(f))
    results = []
    for name in cfg["scenarios"]:
        group = [v for v in data if v["group"] == name]
        if len(group) != PANELS:
            raise ValueError(name)
        retained = [v["retained"] == "True" for v in group]
        low, high = stats_ci.interval_count(retained)
        passed = None
        if name == "memory":
            passed = high <= MAX_SPURIOUS
        elif name in ("symmetric", "asymmetric"):
            passed = low >= MIN_RETAINED
        results.append(
            dict(
                group=name,
                n=PANELS,
                primary=sum(v["primary"] == "True" for v in group),
                retained=sum(retained),
                low=low,
                high=high,
                passes=passed,
            )
        )
    run_ci.table(dest / "summary.csv", results)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("dest", type=Path)
    create(parser.parse_args().dest)
