"""Replay physics observations and frozen V1 gates from the saved per-water ledgers."""

import argparse
import csv
import itertools
import json
import subprocess
import sys
from pathlib import Path
from time import perf_counter

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[4]))
sys.path.insert(0, str(HERE))
import study as s  # noqa: E402

NAMES = [f"hit_{i * 20}fs" for i in range(1, 11)] + ["end_nm", "contacts", "mass"]
CLOCKS = ["prefix_s", "allocate_s", "refresh_and_suffix_s", "score_and_archive_s"]


def check(condition, message):
    if not condition:
        raise ValueError(message)


def read(path):
    return json.loads(path.read_text())


def write(path, rows):
    with path.open("x", newline="") as stream:
        table = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        table.writeheader()
        table.writerows(rows)


def verify(out):
    check(__debug__, "assertions required")
    wall = read(out / "wall.json")
    check(s.digest(out / "freeze.json") == wall["freeze"], "freeze")
    meta = read(out / "freeze.json")
    check(
        meta["arms"] == s.ARMS
        and meta["root"] == s.ROOT
        and meta["threshold"] == s.BOUNDARY
        and meta["inputs"] == s.check_sources(),
        "study",
    )
    check(
        meta["sources"] == {p: s.digest(HERE / p) for p in ["run.py", "study.py", "PROTOCOL.md"]},
        "code",
    )
    arms = list(s.ARMS)
    order = [(a, b) for b in range(4) for a in arms[b:] + arms[:b]]
    check([(v["arm"], v["block"]) for v in wall["ledger"]] == order, "missing block")
    check(0 < sum(v["cold_s"] for v in wall["ledger"]) <= wall["elapsed_s"], "clock")
    return wall


def replay(x, arm, pair, ca, ref, sigma):
    n = 2 * s.ARMS[arm]
    check(str(x["arm"]) == arm and int(x["pair"]) == pair, "label")
    for key in ("prefix", "suffix", "root_energy", "project", "ratio", "scores"):
        check(np.isfinite(x[key]).all(), key)
    np.testing.assert_array_equal(x["energy"][:, 0], x["root_energy"][x["parent"]])
    for stage, key in [(0, "root_seed"), (2, "refresh_seed")]:
        expected = np.array([s.seed(arm, pair, stage, i) for i in range(n)], dtype=np.uint64)
        np.testing.assert_array_equal(x[key], expected)
    for j, parent in enumerate(x["parent"]):
        unit = s.direction(x["prefix"][parent, -1], ref, sigma[ca])
        _, shift, proj, ratio = s.refresh(arm, x["refresh_seed"][j], unit, ca, sigma)
        np.testing.assert_allclose(
            [shift, proj, ratio],
            [x[k][j] for k in ("shift", "project", "ratio")],
            atol=1e-10,
            rtol=0,
        )


def estimate(x, ref, mode):
    parents, y = x["parent"], x["scores"]
    n = len(parents)
    w = x["group_weight"] * (1 if mode == "no_c1" else x["ratio"])
    roots = np.bincount(parents, weights=w, minlength=n)
    value = w @ y
    # Post-hoc, not a primary gate. Conditional expectation of the entire
    # prefix is observed, so only the increment needs a random correction.
    if mode == "increment":
        prefix, _ = s.observables(x["prefix"], ref)
        baseline = np.column_stack(
            [prefix[:, :5], np.repeat(prefix[:, 4:5], 5, axis=1), prefix[:, 5:]]
        )
        value = baseline.mean(0) + w @ (y - baseline[parents])
    return value, roots


def load(out, wall, arm, mode):
    start, mass = s.anchors()
    ca = s.ca_index()
    ref = start[ca]
    sigma = np.sqrt(0.00831446261815324 * 300 / mass)
    system = read(s.RAW / "models.json")["systems"]["explicit"]
    estimates, weights, hits, durations = {}, [], [], []
    costs = dict.fromkeys(CLOCKS + ["setup_s"], 0.0)
    for row in wall["ledger"]:
        if row["arm"] != arm:
            continue
        block = row["block"]
        path = out / f"{arm}-{block}"
        check(
            row == read(path / "parent.json") and s.digest(path / "ledger.json") == row["ledger"],
            "ledger",
        )
        data = read(path / "ledger.json")
        check(
            data["arm"] == arm
            and data["block"] == block
            and data["system"] == system["system_hash"]
            and data["properties"] == system["properties"]
            and data["inputs"] == read(out / "freeze.json")["inputs"],
            "system",
        )
        check([r["pair"] for r in data["pairs"]] == list(range(block, 48, 4)), "pairs")
        check(0 < data["setup_s"] < data["elapsed_s"] < row["cold_s"], "times")
        durations.append(row["cold_s"])
        costs["setup_s"] += data["setup_s"]
        for r in data["pairs"]:
            i = r["pair"]
            f = path / f"pair-{i:02d}.npz"
            check(s.digest(f) == r["sha256"], "archive")
            x, native = s.validate_archive(f)
            replay(x, arm, i, ca, ref, sigma)
            val, roots = estimate(x, ref, mode)
            check(
                r["native"] == native
                and r["roots"] == len(roots)
                and r["surviving_roots"] == np.count_nonzero(roots)
                and r["steps"] == 100 * len(roots)
                and r["c5_block"] == i + 24,
                "accounting",
            )
            check(
                min(r[k] for k in CLOCKS) > 0
                and abs(sum(r[k] for k in CLOCKS) - r["elapsed_s"]) < 1e-8,
                "pair time",
            )
            for k in CLOCKS:
                costs[k] += r[k]
            estimates[i] = val
            weights.extend(roots)
            hits.append(int(x["scores"][:, 9].sum()))
    weights = np.array(weights)
    stats = dict(
        n=len(weights),
        distinct=int(np.count_nonzero(weights)),
        ess_frac=float(weights.mean() ** 2 / np.mean(weights**2)),
        max_relative=float(weights.max() / weights.mean()),
        raw_hits=sum(hits),
        native=native,
        block_s=durations,
        **costs,
    )
    return np.stack([estimates[pair] for pair in range(48)]), stats


def compare(values, reference, stats):
    point = values.mean(0)
    difference = values - reference
    draw = np.random.default_rng(s.ROOT).multinomial(48, np.ones(48) / 48, size=20000) / 48
    delta = draw @ difference
    bounds = np.quantile(delta, [0.025, 0.975], axis=0)
    upper = float(np.quantile(np.max(np.abs(delta) / s.LIMITS, axis=1), 1 - 0.05 / 3))
    error = difference.mean(0)
    idx = int(np.argmax(np.abs(error) / s.LIMITS))
    stats.update(
        upper=upper,
        worst_point=NAMES[idx],
        worst_error=float(error[idx]),
        hit=float(point[9]),
        unresolved=float(point[-1] - point[9]),
        hit_normalized=float(point[9] / point[-1]),
        mass=float(point[-1]),
        quality=bool(upper <= 1 and stats["ess_frac"] >= 0.4 and stats["max_relative"] <= 5),
    )
    return [
        dict(
            name=k,
            estimate=point[i],
            reference=reference[:, i].mean(),
            delta=error[i],
            lo=bounds[0, i],
            hi=bounds[1, i],
            tolerance=s.LIMITS[i],
        )
        for i, k in enumerate(NAMES)
    ]


def analyze(out, dest, label):
    dest.mkdir()
    wall = verify(out)
    mode = "raw" if label in s.ARMS else label
    arm = label if label in s.ARMS else "joint"
    values, stats = load(out, wall, arm, mode)
    write(
        dest / "pairs.csv",
        [dict(pair=i, **dict(zip(NAMES, v, strict=False))) for i, v in enumerate(values)],
    )
    if arm != "ref":
        reference, _ = load(out, wall, "ref", "raw")
        write(dest / "errors.csv", compare(values, reference, stats))
    else:
        stats.update(
            hit=float(values[:, 9].mean()), mass=1.0, unresolved=float(1 - values[:, 9].mean())
        )
    s.save_json(dest / "stats.json", stats)


def ratios(direct, candidate):
    index = np.array(list(itertools.product(range(4), repeat=4)))

    def elapsed(row):
        return np.array(row["block_s"])[index].sum(axis=1) + row["audit_s"]

    samples = elapsed(direct) / elapsed(candidate)
    return [direct["total_s"] / candidate["total_s"], *np.quantile(samples, [0.025, 0.975])]


def run(out, dest, previous=None):
    dest.mkdir(parents=True)
    rows = {}
    for label in [*s.ARMS, "no_c1", "increment"]:
        t0 = perf_counter()
        subprocess.run(
            [
                sys.executable,
                "-B",
                str(HERE / "analyze.py"),
                "--src",
                str(out),
                "--dest",
                str(dest / label),
                "--arm",
                label,
            ],
            check=True,
        )
        dt = perf_counter() - t0
        stats = read(dest / label / "stats.json")
        if previous:
            dt = read(previous / "timing.json")[label]["audit_s"]
        rows[label] = dict(label=label, **stats, audit_s=dt, total_s=sum(stats["block_s"]) + dt)
    s.save_json(dest / "timing.json", rows)
    for label in ("joint", "small"):
        r = rows[label]
        ratio, lo, hi = ratios(rows["direct"], r)
        r.update(
            time_ratio=ratio,
            low=lo,
            high=hi,
            qualifies_100x=bool(r["quality"] and rows["direct"]["quality"] and lo >= 100),
        )
    keys = list(dict.fromkeys(k for r in rows.values() for k in r if k != "block_s"))
    write(dest / "summary.csv", [{k: row.get(k, "") for k in keys} for row in rows.values()])
    print((dest / "summary.csv").read_text())


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("--src", type=Path, default=s.OUT)
    cli.add_argument("--dest", type=Path, required=True)
    cli.add_argument("--arm", choices=[*s.ARMS, "increment", "no_c1"])
    cli.add_argument(
        "--replay-times", type=Path, help="Retain measured clock for reproduction only"
    )
    args = cli.parse_args()
    if args.arm:
        analyze(args.src, args.dest, args.arm)
    else:
        run(args.src, args.dest, args.replay_times)
