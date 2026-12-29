"""Recompute E1/P01 from the portable extract, optionally cross-check the parent archive."""

import argparse
import csv
import gzip
import hashlib
import io
import json
import math
from pathlib import Path

ARCHIVE = Path(__file__).resolve().parent / "results/2026-12-29/E1/P01"
INPUTS = ("controls.csv", "costs.csv", "scores.csv", "runs.json.gz")
DOMAINS = {"1ha8A00": 639, "1kloA01": 734, "1kwgA03": 799, "1e8rA00": 730, "1gcyA02": 797}
METRICS = ("native_mae", "near_new_mae", "rmsf_mae_nm", "rg_mae_nm")
TIMES = ("init_s", "integrate_output_s", "setup_s", "prepare_s", "pilot_s", "md_s")
COMMON = ("domain", "op", "seed", "atoms", "steps", "process_s")
CONTROLS = {"prep": (21900, 200), "ref1": (21901, 5000), "ref2": (21902, 5000)}


def check(ok, detail):
    if not ok:
        raise ValueError(f"Archive mismatch: {detail}")


def encode(rows):
    stream = io.StringIO(newline="")
    writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    return stream.getvalue().encode()


def primary_pass(row):
    return all(float(row[k]) <= float(row["ref_" + k]) + 1e-12 for k in METRICS)


def extract(source):
    """Only same-protocol, final coordinates are eligible for this audit."""
    with gzip.open(source / "runs.json.gz") as stream:
        runs = json.load(stream)
    scores = {}
    with (source / "scores.csv").open(encoding="utf-8") as stream:
        for row in csv.DictReader(stream):
            if row["domain"] in DOMAINS and (row["stage"], row["target"]) == ("xyz", "local"):
                key = (row["domain"], row["op"])
                check(key not in scores, key)
                scores[key] = row
    raw = []
    controls = {}
    for filename in INPUTS[:2]:
        with (source / filename).open(encoding="utf-8") as stream:
            for row in csv.DictReader(stream):
                d, op = row["domain"], row["op"]
                if d not in DOMAINS:
                    continue
                log = runs[f"{d}/{op}"]
                check(log["props"]["DeviceName"] == "Apple M2 Pro", d)
                check(log["props"]["Precision"] == "single", d)
                check((d, op, DOMAINS[d]) == (log["name"], log["op"], log["n"]), d)
                check(all(log[k] == int(row[k]) for k in ("seed", "steps")), op)
                fields = {k: row[k] for k in COMMON}
                fields.update({k: row.get(k, "") for k in TIMES})
                for k in TIMES:
                    if k in row:
                        check(float(row[k]) == log[k], (d, op, k))
                if op in CONTROLS:
                    controls[d, op] = float(row["process_s"])
                else:
                    score = scores.pop((d, op))
                    prep = controls[d, "prep"]
                    reference = prep + min(controls[d, "ref1"], controls[d, "ref2"])
                    check(float(row["prep_s"]) == prep, (d, op))
                    check(float(row["cold_s"]) == prep + float(row["process_s"]), (d, op))
                    check(float(row["reference_s"]) == reference, (d, op))
                    check(log["potential0"] == runs[f"{d}/prep"]["potential"][0], (d, op))
                    check(score["run_s"] == row["process_s"], (d, op))
                    check(score["cold_s"] == row["cold_s"], (d, op))
                    check(score["ref_s"] == row["reference_s"], (d, op))
                    check(int(score["pass_all"]) == primary_pass(score), (d, op))
                for k in METRICS:
                    for col in (k, "ref_" + k):
                        fields[col] = "" if op in CONTROLS else score[col]
                raw.append(fields)
    check(not scores, "unmatched scores")
    return encode(sorted(raw, key=lambda r: (r["domain"], r["op"])))


def summarize(snapshot):
    raw = list(csv.DictReader(io.StringIO(snapshot.decode())))
    check(len(raw) == 101, "expected 101 processes")
    by_domain = {d: {} for d in DOMAINS}
    for row in raw:
        d, op = row["domain"], row["op"]
        check(d in DOMAINS and op not in by_domain[d], (d, op))
        check(int(row["atoms"]) == DOMAINS[d], (d, op))
        times = TIMES[:2] if op in CONTROLS else TIMES[2:]
        wall = float(row["process_s"])
        parts = [float(row[k]) for k in times]
        check(math.isfinite(wall) and min(parts) > 0 and sum(parts) <= wall, (d, op))
        seed, steps = CONTROLS.get(op, (22002 if op.endswith("_b") else 22001, 800))
        check((int(row["seed"]), int(row["steps"])) == (seed, steps), (d, op))
        by_domain[d][op] = row

    out = []
    for d, jobs in sorted(by_domain.items()):
        p = float(jobs["prep"]["process_s"])
        refs = [float(jobs[k]["process_s"]) for k in ("ref1", "ref2")]
        methods = [r for k, r in jobs.items() if k not in CONTROLS]
        n = len(methods) + 2
        modes = {"adaptive", "plain", "fixed", "eight", "moment", "cover", "elastic", "cross"}
        if d not in {"1kwgA03", "1gcyA02"}:
            modes.add("bridge")
        check(set(jobs) == set(CONTROLS) | modes | {op + "_b" for op in modes}, d)
        share = p / n
        budget = (p + min(refs)) / 100
        wall = [float(r["process_s"]) for r in methods]
        blocks = [float(r["pilot_s"]) + float(r["md_s"]) for r in methods]
        total = math.fsum([p, *refs, *wall])
        check(math.isclose(total, math.fsum(t + share for t in refs + wall)), d)
        out.append(
            dict(
                domain=d,
                consumers=n,
                methods=len(methods),
                prep_s=p,
                warm_and_output_s=float(jobs["prep"]["integrate_output_s"]),
                share_s=share,
                budget_s=budget,
                references_s=math.fsum(refs),
                methods_s=math.fsum(wall),
                pilot_and_md_s=math.fsum(blocks),
                total_s=total,
                separate_charge_s=total + (n - 1) * p,
                method_cold_min_s=min(wall) + p,
                method_cold_max_s=max(wall) + p,
                method_allocated_min_s=min(wall) + share,
                method_allocated_max_s=max(wall) + share,
                min_process_over_budget=min(wall) / budget,
                min_pilot_md_over_budget=min(blocks) / budget,
                quality_pass=sum(primary_pass(r) for r in methods),
                time_pass_without_prep=sum(t <= budget for t in wall),
            )
        )
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, help="optional internal/results directory")
    parser.add_argument("--create", type=Path, help="new, non-existing output directory")
    args = parser.parse_args()
    if args.create and not args.source:
        parser.error("--create requires --source")
    if args.source:
        snapshot = extract(args.source)
        manifest = "".join(
            f"{hashlib.sha256((args.source / name).read_bytes()).hexdigest()}  {name}\n"
            for name in INPUTS
        ).encode()
    else:
        snapshot = (ARCHIVE / "processes.csv").read_bytes()
        manifest = (ARCHIVE / "sources.sha256").read_bytes()
    rows = summarize(snapshot)
    data = {"processes.csv": snapshot, "domains.csv": encode(rows), "sources.sha256": manifest}
    data["SHA256SUMS"] = "".join(
        f"{hashlib.sha256(content).hexdigest()}  {name}\n" for name, content in data.items()
    ).encode()
    if args.create:
        args.create.mkdir(parents=True, exist_ok=False)
        for name, content in data.items():
            (args.create / name).write_bytes(content)
    else:
        for name, content in data.items():
            check((ARCHIVE / name).read_bytes() == content, name)
    for k in (
        "prep_s",
        "references_s",
        "methods_s",
        "pilot_and_md_s",
        "total_s",
        "separate_charge_s",
        "quality_pass",
        "time_pass_without_prep",
    ):
        print(f"{k} = {math.fsum(r[k] for r in rows):.6f}")
    print("P01 OK: 5 domains, 5 preparations, 10 references, 86 methods")


if __name__ == "__main__":
    main()
