"""A2 release writer and read-back checks. Run from the repository root with -m."""

import argparse
import csv
import hashlib
import json
import platform
from collections import Counter
from pathlib import Path
from time import perf_counter, process_time

import duckdb
import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq

from . import records, sources

HERE = Path(__file__).resolve().parent
ROOT = sources.ROOT


def hashes(paths):
    return {
        p.relative_to(ROOT).as_posix(): hashlib.sha256(p.read_bytes()).hexdigest()
        for p in sorted(paths)
    }


def materialize(inputs):
    manifest = records.digest(inputs)
    rows = [records.enrich(raw, inputs, manifest) for raw in sources.records()]
    records.validate(rows)
    return pa.Table.from_pylist(rows, schema=records.SCHEMA)


def attack_checks(rows):
    """Change one field at a time on the decoded data, leaving the other evidence intact."""
    i = next(i for i, r in enumerate(rows) if r["kind"] == "segment")
    sample = rows[i]
    errors = {}
    for key, value, reason in (
        ("frame_steps", sample["frame_steps"][::-1], "frame order"),
        ("coordinate_unit", "angstrom", "coordinate unit"),
        ("temperature_K", 450.0, "temperature"),
        ("split", "test", "split leakage"),
        ("bias", "guided", "invalid clock"),
        ("valid_population", True, "unsupported weight or force"),
        ("valid_force", True, "unsupported weight or force"),
        ("transition_time_ps", 0.0, "unobserved transition"),
        ("condition_id", "join_missing_ph", "condition join"),
        ("parent_id", sample["record_id"], "invalid ancestry"),
    ):
        bad = rows.copy()
        bad[i] = dict(sample, **{key: value})
        try:
            records.validate(bad)
        except ValueError as exc:
            if not str(exc).startswith(reason + " at "):
                raise
            errors[key] = str(exc)
        else:
            raise ValueError(f"injection not detected: {key}")
    return errors


def read_checked(path, expected):
    table = pq.ParquetFile(path).read()
    if not table.schema.equals(records.SCHEMA) or table.schema.metadata != records.SCHEMA.metadata:
        raise ValueError("wrong schema")
    rows = table.to_pylist()
    records.validate(rows)
    if not table.equals(expected):
        raise ValueError("source or record changed")
    with duckdb.connect() as c:
        check = c.execute(
            """
            SELECT count(*), count(distinct record_id), count(distinct root_id),
                sum(valid_structure::int), sum(valid_population::int),
                sum(valid_time::int), sum(valid_force::int),
                count(condition_id), count(*) filter (where kind='contacts'), sum(wall_s)
            FROM read_parquet(?)
        """,
            [str(path)],
        ).fetchone()
    counts = (
        len(rows),
        len(rows),
        len({r["root_id"] for r in rows}),
        *(sum(r[k] for r in rows) for k in records.FLAGS),
        sum(r["condition_id"] is not None for r in rows),
        sum(r["valid_contacts"] for r in rows),
    )
    if check[:-1] != counts or abs(check[-1] - sum(r["wall_s"] or 0 for r in rows)) > 1e-7:
        raise ValueError("independent DuckDB count or cost mismatch")
    return rows


def export_csv(path, rows, keys):
    with path.open("x", newline="") as f:
        w = csv.DictWriter(f, fieldnames=keys, extrasaction="ignore", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def summary(rows):
    result = []
    for domain in sorted({r["domain"] for r in rows}):
        group = [r for r in rows if r["domain"] == domain]
        counts = Counter(r["kind"] for r in group)
        result.append(
            dict(
                domain=domain,
                rows=len(group),
                family=group[0]["family"],
                topology=group[0]["topology"],
                **{
                    k: counts[k]
                    for k in (
                        "contacts",
                        "candidate",
                        "placed",
                        "pilot",
                        "reference",
                        "segment",
                        "run",
                        "preparation",
                    )
                },
                **{k: sum(r[k] for r in group) for k in records.FLAGS},
                rejected=sum(r["rejection_reason"] is not None for r in group),
                wall_s=sum(r["wall_s"] or 0 for r in group),
            )
        )
    return result


def run(out, verify=False):
    start, cpu = perf_counter(), process_time()
    if not verify:
        out.mkdir(parents=True, exist_ok=False)
    inputs = hashes(sources.inputs())
    code = hashes(HERE / name for name in ("sources.py", "audit.py", "records.py", "experiment.py"))
    if verify:
        original = json.loads((out / "audit.json").read_text())
        if inputs != original["inputs"] or code != original["code"]:
            raise ValueError("input or code snapshot changed")
    expected = materialize(inputs)
    path = out / "records.parquet"
    if not verify:
        pq.write_table(expected, path, compression="zstd")
    rows = read_checked(path, expected)
    errors = attack_checks(rows)
    fields = [
        "source",
        "domain",
        "run_id",
        "kind",
        "seed",
        "protocol",
        "failure_count",
        "wall_s",
        "cpu_core_s",
        "gpu_device_s",
        "amount",
        "currency",
        "run_log",
    ]
    rejected = [r for r in rows if r["rejection_reason"]]
    if not verify:
        export_csv(out / "costs.csv", [r for r in rows if r["wall_s"] is not None], fields)
        export_csv(
            out / "rejections.csv",
            rejected,
            ["record_id", "kind", "rejection_reason", "run_log", "data_path"],
        )
        domains = summary(rows)
        export_csv(out / "domains.csv", domains, list(domains[0]))
    data = dict(
        inputs=inputs,
        code=code,
        manifest_id=records.digest(inputs),
        rows=len(rows),
        valid={k: sum(r[k] for r in rows) for k in records.FLAGS},
        counts=Counter(r["kind"] for r in rows),
        missing={
            k: sum(r[k] is None for r in rows)
            for k in (
                "family",
                "topology",
                "temperature_K",
                "ph",
                "ligand",
                "assembly",
                "license",
                "condition_id",
                "cpu_core_s",
                "gpu_device_s",
                "amount",
            )
        },
        rejections=Counter(r["rejection_reason"] for r in rejected),
        rejected_injections=errors,
        sha256={
            name: hashlib.sha256((out / name).read_bytes()).hexdigest()
            for name in ("records.parquet", "costs.csv", "rejections.csv", "domains.csv")
        },
    )
    if verify:
        if any(original[k] != v for k, v in data.items()):
            raise ValueError("result or audit mismatch")
    else:
        data.update(
            versions={
                "python": platform.python_version(),
                "pyarrow": pa.__version__,
                "duckdb": duckdb.__version__,
                "numpy": np.__version__,
            },
            audit_wall_s=perf_counter() - start,
            audit_cpu_s=process_time() - cpu,
        )
        (out / "audit.json").write_text(json.dumps(data, indent=2, sort_keys=True) + "\n")
    return {k: data[k] for k in ("rows", "valid", "counts", "rejections")}


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("out", type=Path)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    print(json.dumps(run(args.out, args.verify), indent=2))
