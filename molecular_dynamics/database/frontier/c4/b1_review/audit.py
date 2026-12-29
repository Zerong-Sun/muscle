"""Count raw continuous-coordinate support within each B1 holdout replica."""

import argparse
import csv
import hashlib
import io
import json
import platform
import time
from datetime import datetime
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
SOURCE = Path("b1/v1/results/2026-12-29/03-md")
RUN = Path("results/2026-12-29/C4-B1-001")
FREEZE = "b576cffd289b8d233f3d7e90ec62c94a5d9af0550ec805bbe343e2efcf79b22f"


def digest(blob):
    return hashlib.sha256(blob).hexdigest()


def checked(data, expected):
    if digest(data) != expected:
        raise ValueError("B1 input SHA-256 mismatch")
    return data


def counts(trace, core):
    if trace.ndim != 1 or not trace.size or not np.isfinite(trace).all():
        raise ValueError("one complete finite replica required")
    left = int(np.count_nonzero(trace <= -core))
    right = int(np.count_nonzero(trace >= core))
    middle = len(trace) - left - right
    return dict(left=left, middle=middle, right=right, all_three=int(min(left, middle, right) > 0))


def review(states, summary, data):
    protocol = states["protocol"]
    core = protocol["primary"]["core"]
    if states["role"] != "diagnostics_only" or core != 0.6:
        raise ValueError("unexpected B1 protocol")
    cases, replicas, seen = [], [], set()
    for item in states["cases"]:
        name = item["case"]
        decision = item["decision"]
        if item["valid_time"] is not False or item["valid_population"] is not False:
            raise ValueError("unexpected B1 permission change")
        row = dict(
            case=name,
            decision=decision,
            valid_time=False,
            valid_population=False,
            c4_action="withhold",
            frames_per_replica=item["frames"],
        )
        if name == "villin" and decision == "insufficient_data":
            cases.append(
                dict(**row, reasons="|".join(item["failures"]), reviewed=0, all_three=None)
            )
            continue
        info = summary[name]
        if (
            decision != "continuous_only"
            or info["decision"] != decision
            or info["failed"] != "|".join(item["failed"])
        ):
            raise ValueError(f"inconsistent decision for {name}")
        ids = item["held_out"]
        combined = item["fit"] + ids
        # B1's suffix _q names an unbounded coordinate, never a committor.
        traces = data[name + "_q"]
        if (
            len(ids) != 3
            or len(set(combined)) != 5
            or len(combined) != 5
            or seen.intersection(combined)
            or traces.shape != (3, item["frames"])
        ):
            raise ValueError(f"incomplete or repeated replicas for {name}")
        seen.update(combined)
        group = [
            dict(case=name, record_id=rid, **counts(x, core))
            for rid, x in zip(ids, traces, strict=True)
        ]
        replicas.extend(group)
        cases.append(
            dict(
                **row,
                reasons=info["primary_failures"],
                reviewed=len(group),
                all_three=sum(r["all_three"] for r in group),
            )
        )
    return cases, replicas


def encode(rows):
    stream = io.StringIO()
    writer = csv.DictWriter(stream, fieldnames=rows[0], lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    return stream.getvalue().encode()


def run(out=None):
    start, cpu = time.perf_counter(), time.process_time()
    stamp = datetime.now().astimezone().isoformat()
    source = HERE.parents[1] / SOURCE
    freeze = checked((source / "freeze.json").read_bytes(), FREEZE)
    hashes = json.loads(freeze)["files"]
    files = {
        k: checked((source / k).read_bytes(), hashes[k])
        for k in ("states.json", "summary.csv", "projections.npz")
    }
    summary = csv.DictReader(io.StringIO(files["summary.csv"].decode()))
    with np.load(io.BytesIO(files["projections.npz"]), allow_pickle=False) as data:
        cases, replicas = review(
            json.loads(files["states.json"]), {r["case"]: r for r in summary}, data
        )
    tables = {"cases.csv": encode(cases), "replicas.csv": encode(replicas)}
    meta = dict(
        run=RUN.name,
        source=str(SOURCE),
        freeze_sha256=FREEZE,
        inputs={k: hashes[k] for k in files},
        code_sha256=digest(Path(__file__).read_bytes()),
        outputs={k: digest(v) for k, v in tables.items()},
        scope="diagnostic_counts_only",
        bands=["x <= -0.60", "-0.60 < x < 0.60", "x >= 0.60"],
        cases=len(cases),
        reviewed=len(replicas),
        covered=sum(r["all_three"] for r in replicas),
        conditions_by_covered_replicas={
            str(n): sum(r["all_three"] == n for r in cases) for n in range(4)
        },
    )
    if out is None:
        archive = HERE / RUN
        saved = json.loads((archive / "meta.json").read_bytes())
        if any(saved[k] != v for k, v in meta.items()) or any(
            (archive / k).read_bytes() != v for k, v in tables.items()
        ):
            raise ValueError("C4-B1 archive differs from recomputed audit")
    else:
        out.mkdir(parents=True, exist_ok=False)
        for k, v in tables.items():
            (out / k).write_bytes(v)
        meta.update(
            start=stamp,
            python=platform.python_version(),
            numpy=np.__version__,
            hardware=platform.machine(),
            wall_s=time.perf_counter() - start,
            cpu_s=time.process_time() - cpu,
            gpu_hours=0,
            cost_currency=None,
            table_bytes=sum(map(len, tables.values())),
            failed_retries=0,
        )
        (out / "meta.json").write_text(json.dumps(meta, indent=2) + "\n")
    print(meta["conditions_by_covered_replicas"], meta["covered"], "/", meta["reviewed"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--out", type=Path, help="Write to a fresh directory. Default: verify only."
    )
    run(parser.parse_args().out)
