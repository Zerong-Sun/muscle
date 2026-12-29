"""A1 CLI only. Persist all public receipts before scoring. Never read review.json."""

import argparse
import csv
import hashlib
import io
import itertools
import json
import math
import os
import re
import resource
import subprocess
import sys
import time
from datetime import datetime
from pathlib import Path

HERE = Path(__file__).resolve().parent
FRONT = HERE.parents[2]
ROOT = FRONT.parents[2]
A1 = FRONT / "a1/v1/results/2026-12-29/run-01"
CLI = "molecular_dynamics.database.frontier.a1.v1.benchmark"
KEY = ROOT / "p0/private/dynamic-a1/2026-12-29/run-01.key"
BATCH = "2026-12-29-D1-B02"
SOURCE = HERE.parent / "blind/runs" / BATCH
PRIVATE = ROOT / "p0/private/dynamic-d1-reviewer" / BATCH
OUT = HERE / "runs" / BATCH
HASHES = SOURCE / "training_hashes.json"
TAGS = list(itertools.product(("G0", "G1", "G2", "G5-raw"), (17, 29, 43)))
LOCK = "92d0ef58aad17ed657f7ecf965a37b97faa6965850d0854bff7ed777203367e2"


def need(ok, msg):
    if not ok:
        raise RuntimeError(msg)


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def now():
    return datetime.now().astimezone().isoformat(timespec="microseconds")


def save(path, data):
    """Exclusive write, durable file and directory entry."""
    with path.open("x") as stream:
        stream.write(data)
        stream.flush()
        os.fchmod(stream.fileno(), 0o444)
        os.fsync(stream.fileno())
    fd = os.open(path.parent, os.O_RDONLY)
    try:
        os.fsync(fd)
    finally:
        os.close(fd)


def table(path, rows):
    text = io.StringIO()
    writer = csv.DictWriter(text, fieldnames=list(rows[0]), lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    save(path, text.getvalue())


def check_source():
    file = SOURCE / "manifest.json"
    need(digest(file) == LOCK, "Wrong locked submission manifest")
    meta = json.loads(file.read_bytes())
    expected = {"training_hashes.json", "audit.csv"} | {
        f"submissions/{a}_{s}.json" for a, s in TAGS
    }
    need(set(meta["files"]) == expected, "Unexpected batch contents")
    for path in expected:
        need(digest(SOURCE / path) == meta["files"][path], "Submission changed")
    need(
        meta["inputs"][str((A1 / "public/split.json").relative_to(FRONT))]
        == digest(A1 / "public/split.json"),
        "Wrong A1 split",
    )
    with (FRONT / "d1/v1/classification.csv").open() as f:
        expected_hashes = sorted(r["sequence_sha256"] for r in csv.DictReader(f) if r["topology"])
    need(
        len(expected_hashes) == 5 and json.loads(HASHES.read_bytes()) == expected_hashes,
        "Incorrect declared sequence set",
    )
    return dict(
        manifest=LOCK,
        training=digest(HASHES),
        split=digest(A1 / "public/split.json"),
        benchmark=digest(FRONT / "a1/v1/benchmark.py"),
        script=digest(Path(__file__)),
    )


def cli(action, *args):
    # Do not relay CLI diagnostics: they might disclose task identifiers.
    def cpu():
        usage = resource.getrusage(resource.RUSAGE_CHILDREN)
        return usage.ru_utime + usage.ru_stime

    start, used = time.perf_counter(), cpu()
    p = subprocess.run(
        [sys.executable, "-B", "-m", CLI, action, A1, *args],
        cwd=ROOT,
        capture_output=True,
        check=False,
    )
    need(p.returncode == 0, f"Official {action} failed; stopped without disclosing details")
    return p.stdout.strip(), dict(wall_s=time.perf_counter() - start, cpu_core_s=cpu() - used)


def frozen(arm, seed):
    return PRIVATE / f"{arm}_{seed}.frozen.json"


def freeze():
    meta = check_source()
    need(not OUT.exists() and not PRIVATE.exists(), "Batch already staged")
    PRIVATE.mkdir(mode=0o700, parents=True)
    OUT.mkdir(parents=True)
    rows = []
    for arm, seed in TAGS:
        submission = SOURCE / f"submissions/{arm}_{seed}.json"
        path = frozen(arm, seed)
        raw, elapsed = cli("freeze", submission, path, "--training-hashes", HASHES)
        with path.open("rb") as stream:
            os.fsync(stream.fileno())
        receipt = raw.decode("ascii")
        need(receipt == digest(path), "Receipt mismatch")
        rows.append(
            dict(
                arm=arm,
                seed=seed,
                submission=digest(submission),
                receipt=receipt,
                frozen_at=now(),
                **elapsed,
            )
        )
    need(meta == check_source(), "Input changed during freeze")
    table(OUT / "receipts.csv", rows)
    meta.update(receipts=digest(OUT / "receipts.csv"), sealed_at=now())
    save(OUT / "sealed.json", json.dumps(meta, indent=2) + "\n")
    print("12 official receipts locked", digest(OUT / "sealed.json"))


def receipts(sha):
    need(digest(OUT / "sealed.json") == sha, "Reviewer seal mismatch")
    seal = json.loads((OUT / "sealed.json").read_bytes())
    need(all(seal[k] == v for k, v in check_source().items()), "Version mismatch")
    need(seal["receipts"] == digest(OUT / "receipts.csv"), "Receipts changed")
    with (OUT / "receipts.csv").open() as f:
        rows = list(csv.DictReader(f))
    need([(r["arm"], int(r["seed"])) for r in rows] == TAGS, "Incomplete receipts")
    for (a, s), r in zip(TAGS, rows, strict=True):
        need(
            digest(SOURCE / f"submissions/{a}_{s}.json") == r["submission"]
            and re.fullmatch("[a-f0-9]{64}", r["receipt"]),
            "Missing or invalid receipt",
        )
        # Public reproducibility of the A1 receipt, without a key or raw labels.
        predicted = json.loads((SOURCE / f"submissions/{a}_{s}.json").read_bytes())
        cases = json.loads((A1 / "public/split.json").read_bytes())["cases"]
        paths = {c["id"] for c in cases if c["task"] == "path"}
        need(
            len(paths) == 6
            and all(row["prediction_nm"] is None for row in predicted if row["id"] in paths),
            "Expected six path abstentions",
        )
        payload = dict(
            split_sha256=seal["split"],
            predictions=predicted,
            training_hashes=json.loads(HASHES.read_bytes()),
        )
        raw = json.dumps(
            payload, ensure_ascii=False, sort_keys=True, allow_nan=False, separators=(",", ":")
        )
        need(
            hashlib.sha256((raw + "\n").encode()).hexdigest() == r["receipt"], "A1 receipt mismatch"
        )
    return rows


def wilson(k, n):
    """Two-sided 95% Wilson score interval for one panel per submission."""
    z = 1.959963984540054
    mid = (k + z * z / 2) / (n + z * z)
    radius = z * math.sqrt(k * (1 - k / n) + z * z / 4) / (n + z * z)
    return max(0.0, mid - radius) if k else 0.0, min(1.0, mid + radius) if k < n else 1.0


def aggregate(result):
    d = result["discovery"]
    need(result["exposure"] == "no_declared_exact_overlap", "Unexpected exposure")
    need(
        (d["positive_n"], d["control_n"], result["path"]["n"], result["path"]["scored"])
        == (8, 4, 6, 0),
        "Unexpected evaluation scope",
    )
    need(
        d["confirmed_recall"] is None and d["first_confirmed_cost"] is None,
        "Unexpected physical labels",
    )
    h, fp = d["geometry_hits"], d["false_positives"]
    lo, hi = wilson(h, 8)
    low, high = wilson(fp, 4)
    return dict(
        positives=8,
        controls=4,
        geometry_hits=h,
        geo_recall=h / 8,
        geo_low=lo,
        geo_high=hi,
        false_positives=fp,
        fp_rate=fp / 4,
        fp_low=low,
        fp_high=high,
        within_fp_cap=int(d["within_fp_cap"]),
        abstentions=d["abstentions"],
        path_abstentions=6,
        confirmed_recall=None,
        first_confirmed_cost=None,
    )


def cost(arm, seed):
    rows = json.loads((SOURCE / f"submissions/{arm}_{seed}.json").read_bytes())
    fields = ("wall_s", "cpu_core_s", "gpu_device_s", "storage_bytes", "failures")
    return {k: sum(r["cost"][k] for r in rows) for k in fields}


def score(sha):
    locked = receipts(sha)
    need(
        not (OUT / "complete.json").exists() and not (PRIVATE / "reports").exists(),
        "Private scoring already started",
    )
    need(PRIVATE.stat().st_mode & 0o777 == 0o700, "Review folder must be private")
    # Validate all twelve frozen copies before any invocation of the scoring command.
    for (a, s), r in zip(TAGS, locked, strict=True):
        need(digest(frozen(a, s)) == r["receipt"], "Changed frozen copy")
    (PRIVATE / "reports").mkdir(mode=0o700)
    started = now()
    rows, expenses = [], []
    for (a, s), r in zip(TAGS, locked, strict=True):
        folder = PRIVATE / f"reports/{a}_{s}"
        folder.mkdir(mode=0o700)
        report = folder / "review.json"
        stdout, elapsed = cli("score", KEY, frozen(a, s), r["receipt"], report)
        need(report.stat().st_mode & 0o777 == 0o600, "Report permissions mismatch")
        rows.append(dict(arm=a, seed=s, **aggregate(json.loads(stdout))))
        expenses.append(
            dict(
                arm=a,
                seed=s,
                **cost(a, s),
                score_wall_s=elapsed["wall_s"],
                score_cpu_core_s=elapsed["cpu_core_s"],
            )
        )
    need(locked == receipts(sha), "Seal changed while scoring")
    table(OUT / "aggregate.csv", rows)
    table(OUT / "costs.csv", expenses)
    done = dict(
        seal=sha,
        started=started,
        finished=now(),
        scores=digest(OUT / "aggregate.csv"),
        costs=digest(OUT / "costs.csv"),
    )
    save(OUT / "complete.json", json.dumps(done, indent=2) + "\n")
    print("12 official scores aggregated")


def verify():
    log = json.loads((OUT / "complete.json").read_bytes())
    receipts(log["seal"])
    need(
        digest(OUT / "aggregate.csv") == log["scores"]
        and digest(OUT / "costs.csv") == log["costs"],
        "Aggregate changed",
    )
    with (OUT / "aggregate.csv").open() as f:
        rows = list(csv.DictReader(f))
    need([(r["arm"], int(r["seed"])) for r in rows] == TAGS, "Incomplete aggregation")
    for r in rows:
        need(int(r["within_fp_cap"]) == int(int(r["false_positives"]) == 0), "Wrong cap")
        for name, k, n in (
            ("geo", int(r["geometry_hits"]), 8),
            ("fp", int(r["false_positives"]), 4),
        ):
            need(
                (float(r[name + "_low"]), float(r[name + "_high"])) == wilson(k, n),
                "Wrong interval",
            )
    print("12 public receipts and anonymous summaries verified; no private access")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("stage", choices=["freeze", "score", "verify"])
    parser.add_argument("lock", nargs="?")
    args = parser.parse_args()
    if args.stage == "verify":
        verify()
    else:
        os.umask(0o077)
        if args.stage == "freeze":
            freeze()
        else:
            need(args.lock is not None, "Require receipt collection SHA-256 digest")
            score(args.lock)
