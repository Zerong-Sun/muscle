"""Reconcile local A2 metadata with the fixed B1 split. Never fit new boundaries."""

import argparse
import csv
import hashlib
import io
import json
import platform
import time
from collections import defaultdict
from datetime import datetime
from itertools import combinations
from pathlib import Path

import pyarrow
import pyarrow.parquet as pq

HERE = Path(__file__).resolve().parent
FRONT = HERE.parents[2]
ROOT = FRONT.parents[2]
A2 = FRONT / "a2/v1/results/2026-12-29/run-01"
BASE = FRONT / "b1/v1/results/2026-12-29"
ASSAYS = ROOT / "outputs/dynamic/a2/v1/2026-12-29/run-01"
RESULT = HERE / "results/2026-12-29/C5-handoff-001"
FIELDS = """record_id domain source kind temperature_K temperature_role solvent force_field
    protocol representation valid_time time_scope condition_id ph ligand assembly all_atoms
    state_definition entry_state exit_state transition_time_ps frames save_interval_ps""".split()


def sha(data):
    return hashlib.sha256(data).hexdigest()


def checked(path, expected):
    data = path.read_bytes()
    if sha(data) != expected:
        raise ValueError(f"input changed: {path.name}")
    return data


def encoded(rows):
    buf = io.StringIO()
    writer = csv.DictWriter(buf, fieldnames=list(rows[0]), lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    return buf.getvalue().encode()


def decoded(data):
    return list(csv.DictReader(io.StringIO(data.decode())))


def metadata():
    index = (A2 / "audit.json").read_bytes()
    audit = json.loads(index)
    expected = audit["sha256"]["records.parquet"]
    block = checked(A2 / "records.parquet", expected)
    table = pq.ParquetFile(io.BytesIO(block)).read(columns=FIELDS)
    if (
        len(table) != audit["rows"]
        or sum(table["valid_time"].to_pylist()) != audit["valid"]["valid_time"]
    ):
        raise ValueError("A2 metadata counts changed")
    return table.to_pylist(), dict(
        records_sha256=expected,
        audit_sha256=sha(index),
        path=str(A2.relative_to(ROOT)),
    )


def experimental():
    manifest = ASSAYS / "experiment_audit.json"
    artifacts = json.loads(manifest.read_bytes())
    experiments = {}
    if set(artifacts["parquet_sha256"]) != {"assays.parquet", "v11_md_observations.parquet"}:
        raise ValueError("unexpected experimental tables")
    for name, expected in artifacts["parquet_sha256"].items():
        data = checked(ASSAYS / name, expected)
        links = (
            pq.ParquetFile(io.BytesIO(data))
            .read(columns=["md_run_id", "dynamic_join_allowed"])
            .to_pylist()
        )
        n = (
            artifacts["assays"]
            if name == "assays.parquet"
            else artifacts["literature_observations"]
        )
        if len(links) != n or any(
            r["md_run_id"] is not None or r["dynamic_join_allowed"] is not False for r in links
        ):
            raise ValueError("experimental linkage changed")
        experiments[name] = dict(
            rows=len(links), linked=sum(r["dynamic_join_allowed"] for r in links), sha256=expected
        )
    return dict(
        experimental_manifest=str(manifest.relative_to(ROOT)),
        experimental_sha256=sha(manifest.read_bytes()),
        experiment_tables=experiments,
    )


def summarize(records):
    groups = defaultdict(list)
    attrs = [
        "source",
        "kind",
        "solvent",
        "force_field",
        "temperature_K",
        "temperature_role",
        "protocol",
        "representation",
    ]
    for r in records:
        if r["condition_id"] or any(r[k] for k in ("ph", "ligand", "assembly")):
            raise ValueError("environmental metadata changed")
        if r["all_atoms"] is not False or any(
            r[k] for k in ("entry_state", "exit_state", "state_definition", "transition_time_ps")
        ):
            raise ValueError("new solvent coordinates or event labels need review")
        if not isinstance(r["valid_time"], bool) or (
            r["time_scope"] != ("within_segment" if r["valid_time"] else None)
        ):
            raise ValueError("unsupported clock scope")
        groups[tuple(r[k] for k in attrs)].append(r)
    return [
        dict(
            zip(attrs, key, strict=True),
            rows=len(group),
            within_segment=sum(r["valid_time"] for r in group),
            complete_conditions=sum(bool(r["condition_id"]) for r in group),
            all_atom_records=sum(r["all_atoms"] for r in group),
            labelled_exits=sum(bool(r["exit_state"]) for r in group),
        )
        for key, group in sorted(groups.items())
    ]


def resplits(rows):
    """Count overlapping exploratory splits separately. The original always stays primary."""
    found = set()
    passed = []
    for row in rows:
        fit, test = (tuple(map(int, row[k].split("|"))) for k in ("fit", "held_out"))
        if fit in found or test != tuple(i for i in range(5) if i not in fit):
            raise ValueError("repeated split or replica leakage")
        if row["original"] != str(fit == (0, 1)):
            raise ValueError("replaced original split")
        found.add(fit)
        ok = not (row["rejected"] or row["unstable"])
        if row["passes_all"] != str(ok):
            raise ValueError("inconsistent split outcome")
        if ok:
            passed.append(row["fit"])
    if found != set(combinations(range(5), 2)):
        raise ValueError("missing split")
    return passed


def cases(records):
    fixed, extra = BASE / "03-md", BASE / "04-resplit"
    log = json.loads((extra / "log.json").read_bytes())
    if log["exploratory"] is not True:
        raise ValueError("resplit status changed")
    freeze = json.loads(checked(fixed / "freeze.json", log["source"]))
    states = json.loads(checked(fixed / "states.json", freeze["files"]["states.json"]))
    if states["role"] != "diagnostics_only":
        raise ValueError("B1 role changed")
    groups = defaultdict(list)
    for row in decoded(checked(extra / "splits.csv", log["files"]["splits.csv"])):
        groups[row["case"]].append(row)
    by_id = {r["record_id"]: r for r in records}
    if len(by_id) != len(records):
        raise ValueError("duplicate A2 ID")
    results, used = [], set()
    for case in states["cases"]:
        if case["valid_time"] is not False or case["valid_population"] is not False:
            raise ValueError("new B1 permissions need review")
        name = case["case"]
        if name == "villin":
            ids = case["record_ids"]
            reasons = "|".join(case["failures"])
            nsplit, passes, primary = None, None, None
        else:
            ids = case["fit"] + case["held_out"]
            domain, temp = name.rsplit("_", 1)
            if ids != [f"sampling/{domain}/{temp[:-1]}/{i}" for i in range(5)]:
                raise ValueError("B1/A2 ID mismatch")
            trial = groups.pop(name)
            passes = resplits(trial)
            nsplit = len(trial)
            (original,) = [r for r in trial if r["original"] == "True"]
            if (original["rejected"] != "|".join(case["failed"])) or (
                original["unstable"] != "|".join(case["unstable"])
                or original["passes_all"] != "False"
            ):
                raise ValueError("B1 original mismatch")
            reasons = original["rejected"]
            primary = original["primary"]
        if used.intersection(ids) or len(ids) != len(set(ids)):
            raise ValueError("reused case records")
        used.update(ids)
        chosen = [by_id[k] for k in ids]
        eligible = [
            r
            for r in chosen
            if case["valid_time"]
            and r["valid_time"]
            and r["all_atoms"]
            and r["condition_id"]
            and r["exit_state"]
        ]
        if eligible:
            raise ValueError("review non-empty candidates for matched starting coordinates")
        for row in chosen:
            domain_key = row["domain"]
            if name != (
                "villin" if domain_key == "villin" else f"{domain_key}_{row['temperature_K']:g}K"
            ):
                raise ValueError("condition mismatch")
            tick = row["save_interval_ps"]
            if (
                row["frames"] != case["frames"]
                or tick != case["dt"] * {"ns": 1000, "ps": 1}[case["unit"]]
            ):
                raise ValueError("clock mismatch")
        results.append(
            dict(
                case=name,
                decision=case["decision"],
                joined_ids=len(ids),
                a2_within_segment=sum(r["valid_time"] for r in chosen),
                original_primary=primary,
                original_rejected_checks=reasons,
                exploratory_splits=nsplit,
                exploratory_passes=len(passes) if passes is not None else None,
                passing_fit_ids=";".join(passes) if passes else None,
                b1_time=case["valid_time"],
                exit_eligible_records=len(eligible),
                c5_use="diagnostics_only",
            )
        )
    if groups or len(set(r["case"] for r in results)) != 26:
        raise ValueError("unexpected B1 scope")
    return results, dict(
        freeze_03=log["source"],
        states=freeze["files"]["states.json"],
        log_04=sha((extra / "log.json").read_bytes()),
        splits=log["files"]["splits.csv"],
    )


def run(out=None, rebuild=False):
    wall, cpu = time.perf_counter(), time.process_time()
    stamp = datetime.now().astimezone().isoformat()
    records, origin = metadata()
    if out or rebuild:
        experiment = experimental()
    else:
        experiment = json.loads((RESULT / "meta.json").read_text())["experiment"]
    protocols = summarize(records)
    detail, b1 = cases(records)
    outputs = {"protocols.csv": encoded(protocols), "cases.csv": encoded(detail)}
    meta = dict(
        sources=origin,
        b1=b1,
        code_sha256=sha(Path(__file__).read_bytes()),
        experiment=experiment,
        outputs={k: sha(v) for k, v in outputs.items()},
        a2_rows=len(records),
        within_segment=sum(r["within_segment"] for r in protocols),
        joined_ids=sum(r["joined_ids"] for r in detail),
        conditions=len(detail),
        exploratory_splits=sum(r["exploratory_splits"] or 0 for r in detail),
        exploratory_passes=sum(r["exploratory_passes"] or 0 for r in detail),
        exit_eligible_records=sum(r["exit_eligible_records"] for r in detail),
    )
    if out:
        out.mkdir(parents=True, exist_ok=False)
        for name, value in outputs.items():
            (out / name).write_bytes(value)
        meta.update(
            start=stamp,
            python=platform.python_version(),
            pyarrow=pyarrow.__version__,
            wall_s=time.perf_counter() - wall,
            cpu_s=time.process_time() - cpu,
            gpu_s=0,
            fee=None,
            table_bytes=sum(map(len, outputs.values())),
        )
        (out / "meta.json").write_text(json.dumps(meta, indent=2, sort_keys=True) + "\n")
    else:
        old = json.loads((RESULT / "meta.json").read_text())
        if any(old[k] != v for k, v in meta.items()) or any(
            (RESULT / k).read_bytes() != v for k, v in outputs.items()
        ):
            raise ValueError("C5 handoff archive mismatch")
    print({k: v for k, v in meta.items() if type(v) is int})


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, help="write a new archive without replacing originals")
    parser.add_argument(
        "--rebuild", action="store_true", help="also require the local A2 experiment tables"
    )
    args = parser.parse_args()
    run(args.out, args.rebuild)
