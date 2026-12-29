"""Read-only increment against A2 and B2 v1. Never append to the parent releases."""

import argparse
import json
from collections import defaultdict
from hashlib import sha256
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq
from setup_b2 import INPUT, INT, RESULT, V1, P, check, combinations, digest, read, table

# isort: split
from handoff import CHOICE, _geometry, _identity

BASE = INT.parent / "a2/v1/results/2026-12-29/run-01/records.parquet"
OLD = INPUT / "proposals.parquet"
CHOICES = pa.list_(pa.struct([pa.field("arm", pa.string()), *CHOICE]))
EXTRA = [
    ("pool", pa.string()),
    ("id", pa.int64()),
    ("eligible", pa.bool_()),
    ("selected", pa.bool_()),
    ("selections", CHOICES),
    ("fixed_id", pa.string()),
    ("scaled_id", pa.string()),
    ("source_split", pa.string()),
    ("source_rejection_reason", pa.string()),
    ("fraction", pa.float64()),
    ("trial_reasons", pa.list_(pa.string())),
    ("ca_sha256", pa.string()),
    ("duplicate_of", pa.string()),
    ("duplicate_target_valid", pa.bool_()),
    ("ca_key", pa.string()),
    ("steps", pa.int64()),
    ("stream_seed", pa.int64()),
    ("placed_sha256", pa.string()),
]


def require(ok, label):
    if not ok:
        raise ValueError(label)


def fingerprint(x):
    return sha256(x.tobytes()).hexdigest()


def remember(seen, domain, coords, rid, valid):
    """Retain the earliest usable match. Keep failed provenance if all copies failed."""
    key = domain, fingerprint(coords)
    if key not in seen or (valid and not seen[key][1]):
        seen[key] = rid, valid


def ancestry():
    # The v1 seal also covers its upstream A2 table, raw inputs and internal pools.
    seal = {}
    for line in (V1 / "SHA256SUMS").read_text().splitlines():
        value, name = line.split("  ", 1)
        seal[(V1 / name).resolve()] = value

    def verify(file):
        require(digest(file) == seal[file.resolve()], f"v1 hash mismatch: {file}")

    pools = INT / "results/pools.npz"
    conformations = INT / "results/conformations.npz"
    for f in (BASE, OLD, pools, conformations):
        verify(f)
    records = pq.read_table(BASE, filters=[("kind", "in", ["candidate", "preparation"])])
    history, parents, indices = {}, {}, {}
    with np.load(pools) as archive:
        xyz = dict(archive)
    for r in records.to_pylist():
        n = r["domain"]
        if r["kind"] == "preparation":
            parents[n] = r
        if r["kind"] == "candidate" and r["source"] == "internal":
            x = xyz[r["array_key"]][r["offset"]]
            remember(history, n, x, r["record_id"], r["valid_structure"])
    with np.load(conformations) as archive:
        for n, parent in parents.items():
            name = V1 / "inputs" / f"{n}.npz"
            verify(name)
            verify(INT / "data" / f"{n}.pdb")
            with np.load(name) as data:
                ca = indices[n] = data["ca"]
                np.testing.assert_array_equal(ca, archive[n + "_ca"])
                np.testing.assert_array_equal(data["x0"][ca], archive[n + "_initial"])
            for k, v in _identity(n).items():
                require(parent[k] == v, f"{n}: PDB {k}")
            require(parent["valid_structure"] and parent["split"] == "regression", n)
    previous, arrays = {}, {}
    for row in pq.read_table(OLD).to_pylist():
        n, seed, i = row["domain"], row["seed"], row["id"]
        parent = parents[n]
        for k in (
            "root_id",
            "chain",
            "sequence",
            "sequence_hash",
            "residue_map",
            "parent_structure",
            "temperature_K",
            "force_field",
            "solvent",
        ):
            require(row[k] == parent[k], f"{n}: lineage {k}")
        require(row["parent_id"] == parent["record_id"] and row["split"] == P["split"], n)
        f = INPUT / row["data_path"]
        if f not in arrays:
            verify(f)
            with np.load(f) as data:
                arrays[f] = data["ca_xyz"]
                np.testing.assert_array_equal(arrays[f], data["xyz"][:, indices[n]])
        require(row["source_sha256"] == seal[f] and row["offset"] == i, str(f))
        remember(history, n, arrays[f][i], row["record_id"], row["valid_structure"])
        if row["pool"] == P["source_pool"]:
            previous[n, seed, i] = row
    return records.schema, parents, indices, previous, history


def plans(root, stem, folder, ca):
    fixed, scaled = (read(root / stem / f"{a}.json") for a in P["arms"])
    selected = [
        dict(r, arm=a)
        for a, p in zip(P["arms"], (fixed, scaled), strict=True)
        for r in p["selected"]
    ]
    require(selected == read(folder / "picks.json")["selected"], f"{stem} picks")
    choices, trials = defaultdict(list), defaultdict(list)
    for r in selected:
        choices[r["id"]].append({k: v for k, v in r.items() if k != "id"})
    for trial in scaled["trials"]:
        trials[trial["id"]].append(trial)
    accepted = [i for i, v in trials.items() if not v[-1]["reason"]]
    require(accepted == scaled["updated"], f"{stem} refit")
    with np.load(INPUT / f"{stem}_mixed/pool.npz") as data:
        old = data["xyz"]
    with np.load(root / stem / "updated.npz") as updated:
        np.testing.assert_array_equal(updated["ids"], accepted)
        old[updated["ids"]] = updated["xyz"]
    with np.load(folder / "pool.npz") as data:
        np.testing.assert_array_equal(ca, data["ca"])
        np.testing.assert_array_equal(old, data["xyz"])
    require(np.isfinite(old).all(), f"{stem}: nonfinite")
    return old[:, ca], choices, trials


def branch(folder, stream, row, ca, frozen):
    i = row["id"]
    name = f"{folder.name}/md_{i:02d}"
    log = read(folder / f"md_{i:02d}.json")
    steps = log["steps"]
    error = log["error"] or None
    require(log["id"] == i and log["stream_seed"] == stream and name + ".json" in frozen, name)
    require(
        (steps == 0 and error)
        or (not error and steps == max(c["steps"] for c in row["selections"])),
        f"{name}: length",
    )
    md = dict(row)
    # The shared simulation has one physical parent. fixed_id and scaled_id retain both IDs.
    fixed = any(p["arm"] == "fixed" for p in row["selections"])
    md.update(
        record_id=row["scaled_id"].replace("/scaled/", "/paired/") + "/md",
        parent_id=row["fixed_id"] if fixed else row["scaled_id"],
        run_id=row["scaled_id"].replace("/scaled/", "/paired/"),
        kind="segment" if steps else "run",
        pool="paired",
        protocol="short_md",
        bias="selected_start",
        integrator="LangevinMiddle",
        continuous=bool(steps),
        steps=steps,
        frames=steps // P["stride"],
        offset=0,
        frame_steps=list(range(P["stride"], steps + 1, P["stride"])),
        velocity_seed=log["velocity_seed"],
        stream_seed=stream,
        wall_s=log["wall_s"],
        cpu_core_s=log["cpu_s"],
        run_log=name + ".json",
        failure_count=int(bool(error)),
        duplicate_of=None,
        ca_key=None,
        data_path=None,
        source_sha256=None,
        array_key=None,
        coordinate_unit=None,
        precision=None,
        representation="accounting",
        ca_sha256=None,
    )
    if steps:
        with np.load(folder / f"md_{i:02d}.npz") as data:
            x, full, placed = data["ca_xyz"], data["xyz"], data["placed"]
            require(
                x.shape == (md["frames"], len(ca), 3)
                and np.isfinite(placed).all()
                and np.isfinite(full).all(),
                name,
            )
            np.testing.assert_array_equal(x.astype(full.dtype), full[:, ca])
            if not _geometry(x) or not _geometry(placed[ca]):
                error = "ca_geometry"
        dt = P["dt_ps"]
        md.update(
            data_path=name + ".npz",
            source_sha256=frozen[name + ".npz"],
            array_key="ca_xyz",
            coordinate_unit="nm",
            precision="single",
            representation="CA",
            frame_axis="step",
            time_unit="ps",
            timestep_ps=dt,
            save_interval_ps=P["stride"] * dt,
            segment_start_ps=P["stride"] * dt,
            segment_end_ps=steps * dt,
            ca_sha256=fingerprint(x),
            placed_sha256=fingerprint(placed),
        )
    md.update(valid_structure=not error, rejection_reason=error)
    return md


def export(root, dest):
    root, dest = Path(root), Path(dest)
    for filename in ("proposals.parquet", "segments.parquet", "export_audit.csv"):
        if (dest / filename).exists():
            raise FileExistsError(dest / filename)
    for name in ("frozen.json", "physical.json"):
        check(root / name)
    require(read(root / "protocol.json") == P, "protocol")
    hashes = read(root / "physical.json")
    manifest = sha256(
        json.dumps(
            [digest(f) for f in (V1 / "SHA256SUMS", root / "frozen.json", root / "physical.json")]
        ).encode()
    ).hexdigest()
    schema, parents, indices, old, history = ancestry()
    proposals, segments = [], []
    for n, seed in combinations():
        stem = f"{n}_{seed}"
        folder = root / f"{stem}_paired"
        parent, ca = parents[n], indices[n]
        check(folder / "frozen.json")
        xyz, choices, trials = plans(root, stem, folder, ca)
        physical = read(folder / "physical.json")
        require(physical["ids"] == sorted(choices), f"{stem} dispatch")
        run = f"b2/v2/{n}/{seed}/scaled"
        for i, x in enumerate(xyz):
            src = old[n, seed, i]
            row = {k: src[k] for k in schema.names}
            tid = f"{run}/{i}"
            retry = trials.get(i, [])
            changed = bool(retry and not retry[-1]["reason"])
            reason = None if changed else src["rejection_reason"]
            if not _geometry(x):
                reason = reason or "ca_geometry"
            selected = choices.get(i, [])
            if retry:
                require(
                    src["rejection_reason"] == "clash" and src["method"] in P["shrink_only"], tid
                )
            if selected:
                require(
                    not reason and (not changed or all(p["arm"] == "scaled" for p in selected)), tid
                )
            file = f"{folder.name}/pool.npz"
            row.update(
                record_id=tid,
                run_id=run,
                version="v2",
                parent_id=src["record_id"],
                fixed_id=src["record_id"],
                scaled_id=tid,
                source_split=src["split"],
                split=parent["split"],
                visibility=parent["visibility"],
                family=parent["family"],
                topology=parent["topology"],
                source_rejection_reason=src["rejection_reason"],
                rejection_reason=reason,
                fraction=retry[-1]["fraction"] if changed else 1.0,
                trial_reasons=[t["reason"] for t in retry],
                eligible=not reason,
                pool="scaled",
                id=i,
                selected=bool(selected),
                selections=selected,
                run_log=f"{stem}/scaled.json",
                data_path=file,
                array_key="xyz",
                ca_key="ca",
                source_sha256=hashes[file],
                manifest_id=manifest,
                ca_sha256=fingerprint(x),
                valid_structure=not reason,
                valid_time=False,
                valid_population=False,
                valid_force=False,
            )
            remember(history, n, x, tid, not reason)
            proposals.append(row)
            if selected:
                segments.append(branch(folder, physical["stream_seed"], row, ca, hashes))
    for row in proposals:
        first, valid = history[row["domain"], row["ca_sha256"]]
        if first != row["record_id"]:
            row.update(
                duplicate_of=first,
                duplicate_target_valid=valid,
                valid_structure=False,
                rejection_reason=row["rejection_reason"] or "duplicate_geometry",
            )
    audit = []
    for n, seed in combinations():
        p, s = (
            [r for r in batch if (r["domain"], r["seed"]) == (n, seed)]
            for batch in (proposals, segments)
        )
        audit.append(
            dict(
                domain=n,
                seed=seed,
                proposals=len(p),
                updated=sum(r["fraction"] < 1 for r in p),
                retry_failures=sum(bool(v) for r in p for v in r["trial_reasons"]),
                eligible=sum(r["eligible"] for r in p),
                duplicates=sum(bool(r.get("duplicate_of")) for r in p),
                duplicate_eligible=sum(r["rejection_reason"] == "duplicate_geometry" for r in p),
                valid_proposals=sum(r["valid_structure"] for r in p),
                branches=len(s),
                shared=sum(len({c["arm"] for c in r["selections"]}) == 2 for r in s),
                fixed_slots=sum(c["arm"] == "fixed" for r in s for c in r["selections"]),
                scaled_slots=sum(c["arm"] == "scaled" for r in s for c in r["selections"]),
                failed=sum(r["failure_count"] for r in s),
                valid_segments=sum(r["valid_structure"] for r in s),
                frames=sum(r["frames"] for r in s),
            )
        )
    schema = pa.schema(
        [*schema, *EXTRA],
        metadata={
            b"data_path_base": b"run_directory",
            b"run": P["name"].encode(),
            b"offset_base": b"0",
        },
    )
    dest.mkdir(parents=True, exist_ok=True)
    for name, batch in (("proposals", proposals), ("segments", segments)):
        target = dest / f"{name}.parquet"
        data = pa.Table.from_pylist(batch, schema=schema)
        with target.open("xb") as stream:
            pq.write_table(data, stream, compression="zstd")
        require(pq.ParquetFile(target).read().equals(data), str(target))
    table(dest / "export_audit.csv", audit)
    return audit


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("dest", type=Path)
    parser.add_argument("--root", type=Path, default=RESULT)
    args = parser.parse_args()
    print(json.dumps(export(args.root, args.dest), indent=2))
