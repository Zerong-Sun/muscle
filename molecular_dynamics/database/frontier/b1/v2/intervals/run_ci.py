"""Create one independent, non-overwriting synthetic calibration release."""

import argparse
import csv
import hashlib
import json
import sys
import time
from datetime import datetime
from pathlib import Path

import estimate
import fixtures_ci
import numpy as np
import stats_ci

BASE = Path(__file__).resolve().parent


def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def write_json(p, data):
    p.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")


def table(path, rows):
    with path.open("x", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def versions():
    files = [
        BASE / k
        for k in ("protocol.json", "run_ci.py", "fixtures_ci.py", "estimate.py", "stats_ci.py")
    ]
    files.extend(
        estimate.V1 / k for k in ("experiment.py", "protocol.json", "modes.py", "visits.py")
    )
    return {str(p.relative_to(BASE.parents[1])): digest(p) for p in files}


def simulate(stage, cfg, dest, locked):
    batches = {}
    calls = []
    base = cfg["dev_seed"] if stage == "development" else cfg["test_seed"]
    with (dest / f"{stage}.jsonl").open("x") as out:
        for idx, (group, spec) in enumerate(cfg["scenarios"].items()):
            batches[group] = []
            for j in range(cfg[stage]):
                start, cpu = time.perf_counter(), time.process_time()
                seed = base * 100000 + idx * 1000 + j
                q = fixtures_ci.observations(seed, spec)
                slots = [locked[str(q.shape[1])]] if locked else cfg["slots_per_panel"]
                record = estimate.predict(q, slots, cfg["joint_miscoverage"])
                record.update(
                    group=group, seed=seed, observations=hashlib.sha256(q.tobytes()).hexdigest()
                )
                batches[group].append(record)
                out.write(json.dumps(record, separators=(",", ":"), allow_nan=False) + "\n")
                calls.append(
                    dict(
                        stage=stage,
                        group=group,
                        seed=seed,
                        wall_s=time.perf_counter() - start,
                        cpu_s=time.process_time() - cpu,
                        gpu_hours=0,
                    )
                )
    return batches, calls


def generate(dest, dev_only=False):
    cfg = json.loads((BASE / "protocol.json").read_text())
    stamp = datetime.now().astimezone().isoformat()
    start, cpu = time.perf_counter(), time.process_time()
    dest.mkdir(exist_ok=False, parents=True)
    dev, costs = simulate("development", cfg, dest, None)
    chosen, grid = stats_ci.dev_settings(dev, cfg)
    table(dest / "development.csv", grid)
    write_json(
        dest / "lock.json",
        dict(versions=versions(), settings=chosen, development=digest(dest / "development.jsonl")),
    )
    print("Frozen", chosen, flush=True)
    if dev_only:
        table(dest / "costs.csv", costs)
        return
    settings = json.loads((dest / "lock.json").read_text())["settings"]
    _, test_costs = simulate("test", cfg, dest, settings)
    table(dest / "costs.csv", costs + test_costs)
    write_json(
        dest / "freeze.json", {name: digest(dest / name) for name in ("lock.json", "test.jsonl")}
    )
    score(dest)
    write_json(
        dest / "audit.json",
        dict(
            start=stamp,
            version=sys.version.split()[0],
            numpy=np.__version__,
            gpu_hours=0,
            files={f.name: digest(f) for f in sorted(dest.iterdir())},
            wall_s=time.perf_counter() - start,
            cpu_s=time.process_time() - cpu,
        ),
    )


def score(dest):
    frozen = json.loads((dest / "freeze.json").read_text())
    if any(digest(dest / name) != frozen[name] for name in ("lock.json", "test.jsonl")):
        raise ValueError("Changed predictions or lock")
    lock = json.loads((dest / "lock.json").read_text())
    if versions() != lock["versions"]:
        raise ValueError("Code changed during evaluation")
    cfg = json.loads((BASE / "protocol.json").read_text())
    rng = np.random.default_rng(379919)
    observations = {name: [] for name in cfg["scenarios"]}
    with (dest / "test.jsonl").open() as f:
        for line in f:
            data = json.loads(line)
            observations[data["group"]].append(data)
    if any(len(rows) != cfg["test"] for rows in observations.values()):
        raise ValueError("Incomplete test panels")
    seeds = [r["seed"] for values in observations.values() for r in values]
    with (dest / "development.jsonl").open() as f:
        dev_seeds = {json.loads(line)["seed"] for line in f}
    if dev_seeds.intersection(seeds) or len(seeds) != len(set(seeds)):
        raise ValueError("Duplicate test panel or overlap with development")
    states = []
    overall = []
    for group, rows in observations.items():
        truth = fixtures_ci.oracle(cfg["scenarios"][group])
        k = lock["settings"][str(rows[0]["frames"])]
        summary, details = stats_ci.summarize(group, rows, truth, k, cfg["bootstrap"], rng)
        max_width = max(
            d["mean_width"] / d["confirmed"] if d["mean_width"] is not None else float("inf")
            for d in details
            if d["method"] == "fixed"
        )
        summary["max_relative_width"] = round(max_width, 6) if max_width != float("inf") else None
        summary["passes"] = bool(
            summary["joint_low"] >= cfg["joint_release_target"]
            and summary["delta_low"] > cfg["min_delta_lower"]
            and max_width <= cfg["max_width_over_median"]
        )
        overall.append(summary)
        states.extend(details)
    table(dest / "panels.csv", overall)
    table(dest / "states.csv", states)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("dest", type=Path)
    parser.add_argument("--dev", action="store_true")
    args = parser.parse_args()
    generate(args.dest, args.dev)
