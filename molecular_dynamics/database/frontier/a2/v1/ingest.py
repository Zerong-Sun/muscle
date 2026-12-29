"""Validate an optional B2 v1 handoff and create a separate local regression view.

The input A2 release is never modified. Source masks are upper bounds: selected
starts retain saved step numbers but no clock for training. This mixed-source
view is not an A2 release and must not replace the original records.parquet.
"""

import argparse
import csv
import hashlib
import itertools
import json
import math
from collections import Counter
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq

from . import records, sources

SCHEMA = (
    records.SCHEMA.append(pa.field("duplicate_of", pa.string()))
    .append(pa.field("source_split", pa.string()))
    .with_metadata({b"schema": b"a2-b2-regression-v1"})
)
ID = ("domain", "seed", "pool", "id")


def _require(test, what):
    if not test:
        raise ValueError(what)


def _expect(row, **expected):
    for key, value in expected.items():
        _require(row[key] == value, f"{row.get('record_id', '')} invalid {key}")


def _sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def _path(file):
    return str(file.relative_to(sources.ROOT) if file.is_relative_to(sources.ROOT) else file)


def _read_json(file):
    return json.loads(file.read_text())


def _fingerprint(domain, xyz):
    return domain, hashlib.sha256(xyz.tobytes()).hexdigest()


def _master(path):
    audit = _read_json(path.with_name("audit.json"))
    _require(_sha(path) == audit["sha256"]["records.parquet"], "A2 fingerprint")
    table = pq.ParquetFile(path).read()
    _require(
        table.schema.equals(records.SCHEMA) and table.schema.metadata == records.SCHEMA.metadata,
        "A2 schema",
    )
    rows = table.to_pylist()
    records.validate(rows)
    _require(len(rows) == audit["rows"], "A2 row count")
    history = {}
    with np.load(sources.INT / "pools.npz") as z:
        pools = dict(z)
    for row in rows:
        _expect(
            row,
            split="regression",
            visibility="evaluator_regression",
            manifest_id=audit["manifest_id"],
            source_sha256=audit["inputs"][row["data_path"]],
        )
        row["source_split"] = row["split"]
        if row["kind"] == "candidate" and row["source"] == "internal":
            coords = pools[row["array_key"]][row["offset"]]
            history.setdefault(_fingerprint(row["domain"], coords), row["record_id"])
    for name in ("pools.npz", "conformations.npz"):
        f = sources.INT / name
        _require(_sha(f) == audit["inputs"][_path(f)], f"A2 source {name}")
    return rows, history


def _index(path, parquet):
    if parquet:
        table = pq.ParquetFile(path).read()
        _require(
            table.schema.metadata
            == {b"data_path_base": b"parquet_directory", b"offset_base": b"0"},
            "B2 offsets",
        )
        for field in records.SCHEMA:
            _require(table.schema.field(field.name).type == field.type, f"B2 type {field.name}")
        rows = table.to_pylist()
    else:
        with path.open(newline="") as f:
            rows = list(csv.DictReader(f))
    by_id = {tuple(str(row[k]) for k in ID): row for row in rows}
    _require(rows and len(by_id) == len(rows), f"Missing or duplicate keys in {path.name}")
    return by_id


def _check(row, prep, candidate, step_count=0):
    """Check declarations independently of data-file checks, before pooling sources."""
    d, seed, pool, i = (row[k] for k in ID)
    run = f"b2/v1/{d}/{seed}/{pool}"
    rid = f"{run}/{i}"
    _expect(
        prep,
        record_id=f"internal/{d}/prep",
        source="internal",
        kind="preparation",
        parent_structure=d,
        root_id=d,
        valid_structure=True,
        split="regression",
    )
    for key in (
        "domain",
        "sequence_hash",
        "sequence",
        "residue_map",
        "chain",
        "root_id",
        "parent_structure",
        "temperature_K",
        "solvent",
        "force_field",
    ):
        _require(row[key] == prep[key], f"parent mismatch: {key}")
    for key in ("family", "topology"):
        _require(row[key] in (None, prep[key]), f"ancestry mismatch: {key}")
    _expect(
        row,
        source="b2",
        version="v1",
        split="development",
        visibility="development",
        temperature_K=320,
        temperature_role="target",
        temperature_missing=False,
        ph=None,
        ph_missing=True,
        ligand=None,
        ligand_missing=True,
        assembly=None,
        assembly_missing=True,
        condition_id=None,
        coordinate_unit="nm",
        array_key="ca_xyz",
        representation="CA",
        force_field="ff14SB",
        solvent="OBC2",
        all_atoms=False,
        recomputed=False,
        valid_population=False,
        valid_time=False,
        valid_force=False,
        valid_contacts=False,
        time_scope=None,
        transition_time_ps=None,
        entry_state=None,
        exit_state=None,
        censored=None,
        weight=None,
        weight_type=None,
        weight_source=None,
        weight_error=None,
        path_weight=None,
        path_weight_evidence=None,
        amount=None,
        currency=None,
        gpu_device_s=None,
        state_definition=None,
        box_ref=None,
        topology_ref=None,
        energy_ref=None,
        energy_unit=None,
        force_ref=None,
        force_unit=None,
        checkpoint=None,
        training_batch=None,
        proposal_probability_known=False,
        valid_structure=row["rejection_reason"] is None,
    )
    folder = f"{d}_{seed}_{pool}"
    if candidate:
        _expect(
            row,
            record_id=rid,
            run_id=run,
            parent_id=prep["record_id"],
            kind="candidate",
            data_path=f"{folder}/pool.npz",
            run_log="candidates.csv",
            offset=i,
            frames=1,
            protocol="geometric_proposal",
            bias="proposal",
            integrator=None,
            velocity_seed=None,
            continuous=False,
            frame_steps=[],
            timestep_ps=None,
            save_interval_ps=None,
            time_unit=None,
            frame_axis=None,
            segment_start_ps=None,
            segment_end_ps=None,
            wall_s=None,
            cpu_core_s=None,
        )
    else:
        _require(step_count in (100, 200), "incomplete or unexpected segment")
        _expect(
            row,
            record_id=rid + "/md",
            run_id=rid,
            parent_id=rid,
            kind="segment",
            data_path=f"{folder}/md_{i:02d}.npz",
            run_log="paths.csv",
            offset=0,
            frames=step_count // 20,
            steps=step_count,
            protocol="short_md",
            bias="selected_start",
            integrator="LangevinMiddle",
            continuous=True,
            frame_axis="step",
            time_unit="ps",
            frame_steps=list(range(20, step_count + 1, 20)),
            timestep_ps=0.002,
            save_interval_ps=0.04,
            segment_start_ps=0.04,
            segment_end_ps=step_count * 0.002,
            precision="single",
            failure_count=int(bool(row["rejection_reason"])),
        )
        _require(all(0 <= row[k] < math.inf for k in ("wall_s", "cpu_core_s")), "branch cost")


def _coordinates(path, ca, frames):
    with np.load(path, allow_pickle=False) as data:
        x = data["ca_xyz"]
        _require(x.shape == (frames, len(ca), 3) and np.isfinite(x).all(), "CA layout")
        full = data["xyz"]
        _require(np.array_equal(x.astype(full.dtype), full[:, ca]), "CA index mismatch")
        return x


def _integrate(base, folder):
    rows, history = _master(base)
    count = len(rows)
    preps = {r["domain"]: r for r in rows if r["kind"] == "preparation"}
    design_path = folder.parents[1] / "design.json"
    design = _read_json(design_path)
    _expect(
        design,
        id=folder.name,
        split="development",
        temperature_K=320,
        size=64,
        sample_stride=20,
        dt_ps=0.002,
    )
    _require(set(design["domains"]) == set(preps), "B2 domain coverage")
    _require(
        design["pools"] == ["cross", "mixed"] and design["seeds"] == [22001, 22002],
        "B2 pool coverage",
    )
    inputs = {
        _path(p): _sha(p)
        for p in (base, base.with_name("audit.json"), design_path, Path(__file__).resolve())
    }
    paths = ["proposals.parquet", "segments.parquet", "candidates.csv", "paths.csv"]
    inputs.update({_path(folder / p): _sha(folder / p) for p in paths})
    proposals, segments, candidates, branches = [
        _index(folder / name, name.endswith(".parquet")) for name in paths
    ]
    arrays = {}
    with np.load(sources.INT / "conformations.npz") as z:
        for d in preps:
            path = design_path.parent / "inputs" / f"{d}.npz"
            inputs[_path(path)] = _sha(path)
            with np.load(path) as initial:
                ca = arrays[d] = initial["ca"]
                _require(
                    np.array_equal(ca, z[d + "_ca"])
                    and np.array_equal(initial["x0"][ca], z[d + "_initial"]),
                    "wrong parent start",
                )
    hashes = {}
    for pool in design["pools"]:
        lock = folder / f"{pool}.physical.json"
        inputs[_path(lock)] = _sha(lock)
        frozen = _read_json(lock)
        for domain, seed in itertools.product(design["domains"], design["seeds"]):
            prep, ca = preps[domain], arrays[domain]
            prefix = f"{domain}_{seed}_{pool}/"
            files = {k.removeprefix(prefix): v for k, v in frozen.items() if k.startswith(prefix)}
            _require({"picks.json", "pool.npz", "physical.json"} <= files.keys(), "pool files")
            for file, value in files.items():
                _require(
                    Path(file).name == file and _sha(folder / prefix / file) == value,
                    f"B2 frozen file {prefix}{file}",
                )
            picks = _read_json(folder / prefix / "picks.json")
            stream = _read_json(folder / prefix / "physical.json")
            chosen = {}
            for pick in picks["selected"]:
                chosen.setdefault(pick["id"], []).append(
                    {k: v for k, v in pick.items() if k != "id"}
                )
            _expect(stream, ids=sorted(chosen))
            xyz = _coordinates(folder / prefix / "pool.npz", ca, 64)
            for i in range(64):
                key = domain, str(seed), pool, str(i)
                raw = proposals.pop(key)
                log = candidates.pop(key)
                plan = picks["info"][i]
                _expect(plan, id=i)
                _expect(
                    raw,
                    method=plan["method"],
                    eligible=plan["eligible"],
                    selections=chosen.get(i, []),
                    selected=i in chosen,
                )
                _expect(
                    log,
                    method=raw["method"],
                    eligible=str(raw["eligible"]),
                    selected_any=str(raw["selected"]),
                    rejection_reason=plan["rejection_reason"],
                )
                for candidate in [True, False] if i in chosen else [True]:
                    row = raw if candidate else segments.pop(key)
                    steps = 0 if candidate else max(c["steps"] for c in chosen[i])
                    _check(row, prep, candidate, steps)
                    name = Path(row["data_path"]).name
                    hashes[row["data_path"]] = files[name]
                    _expect(row, source_sha256=files[name])
                    if candidate:
                        x = xyz[i]
                        fingerprint = _fingerprint(domain, x)
                        duplicate = history.get(fingerprint)
                        history.setdefault(fingerprint, row["record_id"])
                        reason = plan["rejection_reason"] or None
                        _require(bool(reason) != row["eligible"], "inconsistent eligibility")
                    else:
                        _require(raw["valid_structure"], "rejected proposal selected")
                        duplicate = None
                        x = _coordinates(folder / row["data_path"], ca, row["frames"])
                        log_file = f"md_{i:02d}.json"
                        _require(log_file in files, "missing branch log hash")
                        md = _read_json(folder / prefix / log_file)
                        _expect(md, id=i, steps=steps, error="", stream_seed=stream["stream_seed"])
                        _expect(
                            row,
                            method=raw["method"],
                            selected=True,
                            eligible=True,
                            selections=raw["selections"],
                            velocity_seed=md["velocity_seed"],
                            wall_s=md["wall_s"],
                            cpu_core_s=md["cpu_s"],
                        )
                        _expect(
                            branches.pop(key),
                            steps=str(steps),
                            velocity_seed=str(md["velocity_seed"]),
                            error="",
                            wall_s=str(md["wall_s"]),
                            cpu_s=str(md["cpu_s"]),
                        )
                        reason = None
                    if not sources._geometry(x):
                        reason = reason or "ca_geometry"
                    _expect(row, rejection_reason=reason)
                    # Keep rejected cases, provenance and costs. Only reduce eligibility.
                    view = {k: row[k] for k in records.SCHEMA.names}
                    view.update(
                        duplicate_of=duplicate,
                        source_split=row["split"],
                        split=prep["split"],
                        family=prep["family"],
                        topology=prep["topology"],
                        visibility=prep["visibility"],
                        data_path=_path(folder / row["data_path"]),
                        run_log=_path(folder / row["run_log"]),
                    )
                    if duplicate and not reason:
                        view.update(valid_structure=False, rejection_reason="duplicate_geometry")
                    rows.append(view)
    _require(not (proposals or segments or branches or candidates), "unmatched B2 records")
    _require({r["manifest_id"] for r in rows[count:]} == {records.digest(hashes)}, "B2 manifest")
    _require(len({r["record_id"] for r in rows}) == len(rows), "duplicate record")
    return rows, count, inputs


def run(base: Path, folder: Path, out: Path, verify=False):
    rows, n, inputs = _integrate(base.resolve(), folder.resolve())
    new = rows[n:]
    data = pa.Table.from_pylist(rows, schema=SCHEMA)
    path = out / "integrated.parquet"
    if not verify:
        out.mkdir(parents=True, exist_ok=False)
        pq.write_table(data, path, compression="zstd")
    readback = pq.ParquetFile(path).read()
    _require(
        readback.equals(data) and readback.schema.metadata == SCHEMA.metadata, "integrated readback"
    )
    result = dict(
        base_rows=n,
        rows=len(rows),
        added=Counter(r["kind"] for r in new),
        duplicates=sum(bool(r["duplicate_of"]) for r in new),
        duplicate_sources=Counter(
            r["duplicate_of"].split("/")[0] for r in new if r["duplicate_of"]
        ),
        valid_by_kind=Counter(r["kind"] for r in new if r["valid_structure"]),
        rejected=Counter(r["rejection_reason"] for r in new if r["rejection_reason"]),
        added_valid={k: sum(r[k] for r in new) for k in records.FLAGS},
        total_valid={k: sum(r[k] for r in rows) for k in records.FLAGS},
        branch_wall_s=sum(r["wall_s"] or 0 for r in new),
        branch_cpu_core_s=sum(r["cpu_core_s"] or 0 for r in new),
        added_md_frames=sum(r["frames"] for r in new if r["kind"] == "segment"),
        inputs=inputs,
        sha256=_sha(path),
    )
    report = out / "ingest.json"
    if verify:
        _require(result == _read_json(report), "ingest manifest changed")
    else:
        report.write_text(json.dumps(result, sort_keys=True, indent=2) + "\n")
    return result


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for arg in ("base", "folder", "out"):
        cli.add_argument(arg, type=Path)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    print(json.dumps(run(args.base, args.folder, args.out, args.verify), indent=2))
