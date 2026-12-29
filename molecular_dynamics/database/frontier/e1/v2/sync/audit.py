"""Recompute the local OpenCL probe reports. Does not load the driver or require OpenMM."""

import argparse
import csv
import hashlib
import io
import json
import math
import shutil
from datetime import datetime
from pathlib import Path

HERE = Path(__file__).resolve().parent
MD = HERE.parents[4]
ROOT = HERE / "results/2026-12-29/E1"
ENGINES = ("stock", "v16", "loop")
ROLES = ("trace", "control")
PHASES = ("step", "energy", "positions")
BLOCKING = ("wait", "finish", "read", "write", "map")
SUBMIT = ("submit_read", "submit_write", "submit_map")
FILES = ["plan.json", "process.jsonl", "load.jsonl"]
for arm in ENGINES:
    for role in ROLES:
        FILES.extend(f"{arm}_{role}/{f}" for f in ("samples.json", "log.txt"))
    FILES.append(f"{arm}_trace/calls.csv")


def require(ok, what):
    if not ok:
        raise ValueError(f"Probe check failed: {what}")


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read_lines(path):
    return [json.loads(row) for row in path.read_text().splitlines()]


def table(rows):
    stream = io.StringIO(newline="")
    writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    return stream.getvalue().encode()


def union_ns(entries):
    end = total = 0
    for start, stop, *_ in sorted(entries):
        total += max(0, stop - max(start, end))
        end = max(end, stop)
    return total


def group(events, op):
    return [e for e in events if e[2] == op]


def split(arm, samples, calls):
    stages = []
    n = 0
    for phase_id, phase in enumerate(PHASES):
        entries = []
        elapsed = 0
        for row in samples:
            start, stop = row["times_ns"][phase_id : phase_id + 2]
            elapsed += stop - start
            entries.extend(e for e in calls if start <= e[0] <= e[1] <= stop)
        n += len(entries)
        blocks = [e for e in entries if e[2] in BLOCKING]
        submits = [e for e in entries if e[2] in SUBMIT]
        duration = union_ns(blocks)
        require(0 <= duration <= elapsed and entries, (arm, phase))
        item = dict(
            engine=arm,
            phase=phase,
            host_ns=elapsed,
            blocking_ns=duration,
            main_blocking_ns=union_ns(e for e in blocks if e[4]),
            blocking_pct=round(100 * duration / elapsed, 5),
            submit_n=len(submits),
            submit_ns=union_ns(submits),
        )
        for op in BLOCKING:
            rows = group(entries, op)
            item[op + "_n"] = len(rows)
            item[op + "_ns"] = union_ns(rows)
        for op in ("read", "write", "map", *SUBMIT):
            item[op + "_bytes"] = sum(e[3] for e in group(entries, op))
        stages.append(item)
    # Do not silently assign a multi-stage call to a single phase.
    require(n == len(calls), (arm, "crossing or unassigned call"))
    return stages


def check_arm(base, arm):
    samples = []
    for role in ROLES:
        folder = base / f"{arm}_{role}"
        log = (folder / "log.txt").read_text()
        if arm == "v16":
            require("V16 2,7,8,9,0,256 0" in log and "V14 5 42 40 36" in log, arm)
        if arm == "loop":
            require("BCC rect 32 30 24 0.7 " in log, arm)
        data = json.loads((folder / "samples.json").read_text())
        require(data["traced"] == (role == "trace"), role)
        device = data["device"]
        require(device["DeviceName"] == "Apple M2 Pro" and device["Precision"] == "single", arm)
        rows = data["rows"]
        require([r["step"] for r in rows] == list(range(50, 251, 50)), arm)
        stamps = [t for r in rows for t in r["times_ns"]]
        require(len(stamps) == 20 and stamps == sorted(set(stamps)), arm)
        samples.append(rows)

    trace, control = samples
    pairs = []
    for a, b in zip(trace, control, strict=True):
        row = dict(
            engine=arm,
            step=a["step"],
            positions_equal=int(len(a["x"]) == 64 and a["x"] == b["x"]),
            kinetic_abs_kj_mol=abs(a["kinetic"] - b["kinetic"]),
            potential_abs_kj_mol=abs(a["potential"] - b["potential"]),
        )
        require(math.isfinite(row["potential_abs_kj_mol"]), row)
        require(row["positions_equal"] and not row["kinetic_abs_kj_mol"], row)
        pairs.append(row)
    with (base / f"{arm}_trace/calls.csv").open() as stream:
        calls = []
        for r in csv.DictReader(stream):
            op, begin, end = r["op"], int(r["start_ns"]), int(r["stop_ns"])
            require(r["code"] == "0" and begin <= end and op in BLOCKING + SUBMIT, r)
            calls.append((begin, end, op, int(r["bytes"]), int(r["main"])))
    phases = split(arm, trace, calls)
    active = sum(p["host_ns"] for p in phases)
    blocked = sum(p["blocking_ns"] for p in phases)
    totals = dict(
        engine=arm,
        calls=len(calls),
        observed_ns=active,
        blocking_ns=blocked,
        blocking_pct=round(100 * blocked / active, 5),
        wait_ns=phases[0]["wait_ns"],
        energy_read_ns=phases[1]["read_ns"],
        position_read_ns=phases[2]["read_ns"],
        max_potential_abs_kj_mol=max(r["potential_abs_kj_mol"] for r in pairs),
    )
    return totals, phases, pairs


def analyze(base):
    plan = json.loads((base / "plan.json").read_text())
    for key, value in {"seed": 101, "steps": 250, "stride": 50, "dt_fs": 2}.items():
        require(plan[key] == value, key)
    for path, sha in plan["sources"].items():
        require(digest(MD / path) == sha, path)
    inputs = {}
    for f in ("measured.sha256", "generated.sha256"):
        for line in (HERE.parents[1] / "v1/build" / f).read_text().splitlines():
            sha, name = line.split()
            inputs[name] = sha
    require(len(plan["plugins"]) == 3, "plugins")
    for name, sha in plan["plugins"].items():
        require(inputs[name] == sha, name)
    ledger = read_lines(base / "process.jsonl")
    require(
        [(r["engine"], r["role"]) for r in ledger] == [(a, b) for a in ENGINES for b in ROLES],
        "order",
    )
    require(all(not r["rc"] and r["wall_s"] > 0 for r in ledger), "processes")
    require(read_lines(base / "load.jsonl"), "monitor")
    summary, phases, checks = [], [], []
    for arm in ENGINES:
        row, segments, pairs = check_arm(base, arm)
        summary.append(row)
        phases.extend(segments)
        checks.extend(pairs)
    print(
        base.name,
        "process s",
        sum(r["wall_s"] for r in ledger),
        "calls",
        sum(r["calls"] for r in summary),
        "matched states",
        len(checks),
        "potential differences",
        sum(r["potential_abs_kj_mol"] > 0 for r in checks),
    )
    return {"summary.csv": table(summary), "phases.csv": table(phases), "pairs.csv": table(checks)}


def audit(base, source=None):
    files = list(FILES)
    if base.name == "Y02":
        guard = source.parent / "exclusive/Y02.jsonl" if source else base / "exclusive.jsonl"
        watch = read_lines(guard)
        ledger = read_lines((source or base) / "process.jsonl")
        require(
            watch[0]["phase"] == "before"
            and watch[-1]["phase"] == "end"
            and watch[-1]["rc"] == 0
            and not watch[-1]["overlap"]
            and datetime.fromisoformat(watch[0]["time"])
            <= datetime.fromisoformat(ledger[0]["start"])
            and datetime.fromisoformat(watch[-1]["time"])
            >= datetime.fromisoformat(ledger[-1]["stop"])
            and all(r["foreign"] == 0 for r in watch[:-1])
            and any(r["own"] > 0 for r in watch[:-1]),
            "unverified GPU exclusivity",
        )
        reference = json.loads((ROOT / "Y01/plan.json").read_text())
        plan = json.loads(((source or base) / "plan.json").read_text())
        for key in ("sources", "plugins"):
            require(reference[key] == plan[key], key)
        files.append("exclusive.jsonl")
    if source:
        require(not base.exists(), "result directory already exists")
        require(
            digest(source / "e1_opencl.dylib")
            == json.loads((source / "plan.json").read_text())["probe_sha256"],
            "probe binary",
        )
        payload = analyze(source)
        base.mkdir(parents=True)
        for name in FILES:
            (base / name).parent.mkdir(exist_ok=True)
            shutil.copyfile(source / name, base / name)
        if base.name == "Y02":
            shutil.copyfile(guard, base / "exclusive.jsonl")
        for name, data in payload.items():
            (base / name).write_bytes(data)
    else:
        payload = analyze(base)
    for name, data in payload.items():
        require((base / name).read_bytes() == data, name)
    hashes = "".join(f"{digest(base / name)}  {name}\n" for name in sorted(files + list(payload)))
    if source:
        (base / "SHA256SUMS").write_text(hashes)
    require((base / "SHA256SUMS").read_text() == hashes, base)


def compare():
    for arm in ENGINES:
        for role in ROLES:
            trial = f"{arm}_{role}"
            a, b = [
                json.loads((ROOT / y / trial / "samples.json").read_text())["rows"]
                for y in ("Y01", "Y02")
            ]
            for x, y in zip(a, b, strict=True):
                require(x["x"] == y["x"] and x["kinetic"] == y["kinetic"], trial)
        for stage in ("Y01", "Y02"):
            folder = ROOT / stage / f"{arm}_trace"
            with (folder / "calls.csv").open() as stream:
                records = list(csv.DictReader(stream))
            require(all(r["main"] == "1" for r in records), (stage, arm, "thread"))
            waits = []
            for sample in json.loads((folder / "samples.json").read_text())["rows"]:
                start, stop = sample["times_ns"][:2]
                entries = [
                    (int(r["start_ns"]), int(r["stop_ns"]))
                    for r in records
                    if r["op"] == "wait" and start <= int(r["start_ns"]) < stop
                ]
                require(len(entries) == 50, (stage, arm, "event count"))
                waits.append(union_ns(entries) / 1e6)
            print(f"{stage} {arm}: 50-step waits {min(waits):.2f} to {max(waits):.2f} ms")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--archive", choices=("Y01", "Y02"))
    p.add_argument("--source", type=Path)
    args = p.parse_args()
    if bool(args.archive) != bool(args.source):
        p.error("supply both --archive and --source or neither")
    if args.archive:
        audit(ROOT / args.archive, args.source)
    else:
        for name in ("Y01", "Y02"):
            audit(ROOT / name)
        compare()
