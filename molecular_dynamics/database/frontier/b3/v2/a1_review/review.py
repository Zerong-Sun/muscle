"""A1 reviewer for the frozen B3 handoff. Only panel totals leave official scoring."""

import argparse
import csv
import hashlib
import json
import math
import os
import sys
import tempfile
import time
from itertools import product
from pathlib import Path
from statistics import NormalDist

HERE = Path(__file__).resolve().parent
A1 = HERE.parents[2] / "a1/v1"
RELEASE = A1 / "results/2026-12-29/run-01"
PUBLIC = RELEASE / "public/split.json"
BUNDLE = HERE.parent / "results/2026-12-29/a1"
ARCHIVE = HERE / "results/2026-12-29/r01"
sys.path.insert(0, str(HERE.parents[5]))
from molecular_dynamics.database.frontier.a1.v1 import benchmark  # noqa: E402


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def rows(path):
    with path.open() as stream:
        return list(csv.DictReader(stream))


def require(test, description):
    if not test:
        raise ValueError(description)


def table(path, items):
    with path.open("x", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(items[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(items)
    path.chmod(0o444)


def inputs():
    return {
        os.path.relpath(p, HERE): sha(p)
        for p in (
            PUBLIC,
            A1 / "benchmark.py",
            A1 / "scoring.py",
            BUNDLE / "manifest.json",
            BUNDLE / "receipts.csv",
            Path(__file__).resolve(),
        )
    }


def wilson(k, n):
    require(0 <= k <= n and n > 0, "invalid binomial count")
    z = NormalDist().inv_cdf(0.975)
    m = k + z * z / 2
    r = z * math.sqrt(k * (1 - k / n) + z * z / 4)
    return max(0.0, (m - r) / (n + z * z)), min(1.0, (m + r) / (n + z * z))


def certify(out):
    source = json.loads((BUNDLE / "manifest.json").read_bytes())
    public_hash = sha(PUBLIC)
    require(source["split_sha256"] == public_hash, "changed public task file")
    for name, expected in source["files"].items():
        require(sha(BUNDLE / name) == expected, "changed search handoff")
    receipts = rows(BUNDLE / "receipts.csv")
    methods = ("restart", "direct", "frontier", "hybrid", "reap_like")
    trials = list(product(methods, range(31901, 31907)))
    require([(r["arm"], int(r["seed"])) for r in receipts] == trials, "incomplete trial set")
    for row in receipts:
        f = BUNDLE / "frozen" / row["file"]
        require(
            f.name == f"{row['arm']}_{row['seed']}.json" and sha(f) == row["sha256"],
            "receipt mismatch",
        )
        obj = json.loads(f.read_bytes())
        with tempfile.TemporaryDirectory(dir=HERE) as d:
            # Recreate exactly the *public* receipt from the inert submitter JSON.
            sub = Path(d) / "submission.json"
            sub.write_bytes(benchmark.encode(obj["predictions"]))
            rebound = benchmark.freeze(RELEASE, sub, Path(d) / "check.json", obj["training_hashes"])
            require(rebound == row["sha256"], "official receipt mismatch")
        row["reviewer_sha256"] = rebound
        row["public_sha256"] = public_hash
    table(out / "receipts.csv", receipts)
    return receipts


def totals(row, key):
    # No reviewer report, answer, task label or key material is written to disk.
    result = benchmark.score(RELEASE, key, BUNDLE / "frozen" / row["file"], row["reviewer_sha256"])
    d = result["discovery"]
    return dict(
        arm=row["arm"],
        seed=row["seed"],
        **d,
        paths=result["path"]["n"],
        paths_scored=result["path"]["scored"],
        exposure=result["exposure"],
    )


def aggregate(out, receipts, results):
    trials = rows(BUNDLE / "costs.csv")
    tasks = rows(BUNDLE / "tasks.csv")
    searched = {r["slot"] for r in tasks if r["status"] == "searched"}
    discovery = sum(r["task"] == "discovery" for r in tasks)
    n_paths = len(tasks) - discovery
    by_seed, by_arm = [], []
    require(len(receipts) == len(results), "missing panel score")
    for row, result in zip(receipts, results, strict=True):
        arm, seed = row["arm"], row["seed"]
        require((arm, seed) == (result["arm"], result["seed"]), "wrong arm")
        run = [r for r in trials if (r["arm"], r["seed"]) == (arm, seed)]
        require(
            len(run) == len(searched) and {r["case"] for r in run} == searched, "cost omissions"
        )
        n, m = int(result["positive_n"]), int(result["control_n"])
        h, f = int(result["geometry_hits"]), int(result["false_positives"])
        submitted = int(row["submitted"])
        require(
            n + m == discovery
            and h + f <= submitted
            and submitted + int(result["abstentions"]) == discovery
            and int(result["paths"]) == n_paths
            and int(result["paths_scored"]) == 0,
            "official score incompatible with submitted counts",
        )
        ri, si = wilson(h, n)
        fi, gi = wilson(f, m)
        by_seed.append(
            dict(
                arm=arm,
                seed=seed,
                searched=len(run),
                submitted=submitted,
                input_rejected=discovery - len(run),
                searched_abstain=len(run) - submitted,
                positives=n,
                hits=h,
                recall=h / n,
                recall95_low=ri,
                recall95_high=si,
                controls=m,
                false_positives=f,
                fp_rate=f / m,
                fp95_low=fi,
                fp95_high=gi,
                fp_cap_met=int(f == 0),
                steps=sum(int(r["steps"]) for r in run),
                cpu_core_s=sum(float(r["cpu_s"]) for r in run),
                wall_s=sum(float(r["wall_s"]) for r in run),
                trace_bytes=sum(int(r["bytes"]) for r in run),
            )
        )
    require(len(trials) == sum(s["searched"] for s in by_seed), "unexpected trials")
    for method in dict.fromkeys(s["arm"] for s in by_seed):
        values = [s for s in by_seed if s["arm"] == method]
        summary = dict(arm=method, seeds=len(values))
        for k in (
            "searched",
            "submitted",
            "input_rejected",
            "searched_abstain",
            "steps",
            "cpu_core_s",
            "wall_s",
            "trace_bytes",
        ):
            summary[k] = sum(v[k] for v in values)
        for k in ("hits", "false_positives", "recall", "fp_rate"):
            summary[k + "_min"] = min(v[k] for v in values)
            summary[k + "_max"] = max(v[k] for v in values)
        by_arm.append(summary)
    table(out / "per_seed.csv", by_seed)
    table(out / "methods.csv", by_arm)


def review(out, key=None):
    t, c = time.perf_counter(), time.process_time()
    code = inputs()
    out.mkdir(parents=True, exist_ok=False)
    receipts = certify(out)
    receipt_ns = time.time_ns()
    logged = time.strftime("%Y-%m-%dT%H:%M:%S%z")
    if key is not None:
        scoring_start_ns = time.time_ns()
        start, cpu = time.perf_counter(), time.process_time()
        results = [totals(r, key) for r in receipts]
        seconds = time.perf_counter() - start
        core = time.process_time() - cpu
        table(out / "official.csv", results)
    else:
        scoring_start_ns = seconds = core = None
        results = rows(ARCHIVE / "official.csv")
    aggregate(out, receipts, results)
    require(code == inputs(), "source changed")
    metadata = dict(
        inputs=code,
        reviewer_verified=key is not None,
        receipts_saved=logged,
        receipt_ns=receipt_ns,
        scoring_start_ns=scoring_start_ns,
        scoring_s=seconds,
        scoring_cpu_s=core,
        files={p.name: sha(p) for p in sorted(out.glob("*.csv"))},
        end=time.strftime("%Y-%m-%dT%H:%M:%S%z"),
        wall_s=time.perf_counter() - t,
        cpu_s=time.process_time() - c,
    )
    (out / "manifest.json").write_bytes(benchmark.encode(metadata))
    print("Verified public receipts:", len(receipts), "official review:", key is not None)


def verify(key):
    stamp = json.loads((ARCHIVE / "manifest.json").read_bytes())
    require(
        stamp["inputs"] == inputs() and stamp["reviewer_verified"],
        "missing review or changed source",
    )
    for filename, checksum in stamp["files"].items():
        require(sha(ARCHIVE / filename) == checksum, "archived review changed")
    with tempfile.TemporaryDirectory(dir=HERE) as tmp:
        new = Path(tmp) / "check"
        review(new, key)
        for p in new.glob("*.csv"):
            require(p.read_bytes() == (ARCHIVE / p.name).read_bytes(), f"mismatch: {p.name}")
    print("Reviewer archive checks passed.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--key", type=Path, help="Local reviewer key for official evaluation")
    parser.add_argument("--out", type=Path, help="New archive directory. Requires --key")
    args = parser.parse_args()
    if args.out:
        if not args.key:
            parser.error("--out requires --key")
        review(args.out, args.key)
    else:
        verify(args.key)
