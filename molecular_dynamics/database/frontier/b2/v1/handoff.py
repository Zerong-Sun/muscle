"""Export B2 development structures. Resolve data_path beside each Parquet file.

One row per proposal or physical branch, even when policies share a branch.
selections[].steps refers to a policy's requested prefix of the saved trajectory.
The clock starts after preparation and never covers the jump from the input.
"""

import json
from collections import defaultdict
from hashlib import sha256
from operator import itemgetter
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq

DATA = Path(__file__).resolve().parents[2] / "internal/data"
AA = dict(
    zip(
        "ALA CYS ASP GLU PHE GLY HIS ILE LYS LEU MET ASN PRO GLN ARG SER THR VAL TRP TYR".split(),
        "ACDEFGHIKLMNPQRSTVWY",
        strict=True,
    ),
    HSD="H",
    HSP="H",
)
KEY = itemgetter("domain", "seed", "pool", "id")
CHOICE = pa.struct(
    [("policy", pa.string()), ("role", pa.string()), ("rank", pa.int64()), ("steps", pa.int64())]
)
# A2 v1 field names and nullable types, extended with B2 selection metadata.
FIELDS = {
    pa.string(): """
        record_id source kind domain sequence_hash sequence chain parent_structure family topology
        condition_id temperature_role ligand assembly license version split method root_id run_id
        parent_id protocol bias force_field integrator solvent rejection_reason weight_type
        weight_source state_definition entry_state exit_state data_path array_key source_sha256
        coordinate_unit run_log training_batch visibility manifest_id path_weight_evidence
        box_ref topology_ref precision energy_ref energy_unit force_ref force_unit checkpoint
        currency time_scope time_unit representation frame_axis pool
    """,
    pa.float64(): """
        temperature_K ph timestep_ps save_interval_ps segment_start_ps segment_end_ps
        transition_time_ps weight weight_error path_weight cpu_core_s gpu_device_s wall_s amount
    """,
    pa.int64(): "seed velocity_seed offset frames failure_count id",
    pa.bool_(): """
        valid_structure valid_population valid_time valid_force ph_missing temperature_missing
        ligand_missing assembly_missing continuous censored proposal_probability_known all_atoms
        recomputed valid_contacts eligible selected
    """,
}
SCHEMA = pa.schema(
    [(name, dtype) for dtype, names in FIELDS.items() for name in names.split()]
    + [
        ("residue_map", pa.list_(pa.string())),
        ("frame_steps", pa.list_(pa.int64())),
        ("selections", pa.list_(CHOICE)),
    ],
    metadata={b"data_path_base": b"parquet_directory", b"offset_base": b"0"},
)


def _identity(domain):
    sites = []
    with (DATA / f"{domain}.pdb").open() as stream:
        for line in stream:
            if line.startswith("ENDMDL"):
                break
            if line.startswith(("ATOM", "HETATM")) and line[12:16].strip() == "CA":
                sites.append((line[21], line[22:27].strip(), line[17:21].strip()))
    (chain,) = {site[0] for site in sites}
    if len({site[:2] for site in sites}) != len(sites):
        raise ValueError(f"Ambiguous residue map: {domain}")
    seq = "".join(AA[site[2]] for site in sites)
    return dict(
        root_id=domain,
        parent_structure=domain,
        chain=chain,
        sequence=seq,
        sequence_hash=sha256(seq.encode()).hexdigest(),
        residue_map=[":".join(s) for s in sites],
    )


def _load(path, frames, n):
    with np.load(path, allow_pickle=False) as arrays:
        xyz = arrays["ca_xyz"]
    if xyz.shape != (frames, n, 3):
        raise ValueError(f"Unexpected coordinate layout: {path}, {xyz.shape}")
    return xyz


def _geometry(x):
    """A2's minimal C-alpha check in nm, applied to every saved frame."""
    if not np.isfinite(x).all() or (np.linalg.norm(np.diff(x, axis=-2), axis=-1) > 0.45).any():
        return False
    i, j = np.triu_indices(x.shape[-2], 1)
    return bool((np.linalg.norm(x[..., i, :] - x[..., j, :], axis=-1) >= 0.25).all())


def export(out, candidates, selected, paths, destination=None):
    destination = destination or out
    choices = defaultdict(list)
    for pick in selected:
        choices[KEY(pick)].append({field.name: pick[field.name] for field in CHOICE})
    md = {KEY(path): path for path in paths}
    if len(md) != len(paths) or md.keys() - choices.keys():
        raise ValueError("Duplicate or unselected MD branch")
    pools, hashes = {}, {}
    identities = {domain: _identity(domain) for domain in {c["domain"] for c in candidates}}
    proposals, segments = [], []
    seen = set()
    for candidate in candidates:
        key = KEY(candidate)
        domain, seed, pool, i = key
        if key in seen or not 0 <= i < 64:
            raise ValueError(f"Invalid or duplicate proposal: {key}")
        seen.add(key)
        identity = identities[domain]
        n = len(identity["sequence"])
        folder = Path(f"{domain}_{seed}_{pool}")
        raw = folder / "pool.npz"
        if raw not in pools:
            pools[raw] = _load(out / raw, 64, n)
            hashes[raw.as_posix()] = sha256((out / raw).read_bytes()).hexdigest()
        reason = candidate["rejection_reason"] or None
        if not candidate["eligible"]:
            reason = reason or "pool_screen"
        if not _geometry(pools[raw][i]):
            reason = reason or "ca_geometry"
        run = f"b2/v1/{domain}/{seed}/{pool}"
        rid = f"{run}/{i}"
        base = dict(
            **identity,
            domain=domain,
            seed=seed,
            pool=pool,
            id=i,
            method=candidate["method"],
            eligible=candidate["eligible"],
            selected=key in choices,
            selections=choices.get(key, []),
            source="b2",
            version="v1",
            split="development",
            visibility="development",
            temperature_K=320,
            temperature_role="target",
            license="CC-BY-4.0",
            temperature_missing=False,
            ph_missing=True,
            ligand_missing=True,
            assembly_missing=True,
            proposal_probability_known=False,
            all_atoms=False,
            recomputed=False,
            valid_contacts=False,
            force_field="ff14SB",
            solvent="OBC2",
            valid_population=False,
            valid_time=False,
            valid_force=False,
        )
        proposals.append(
            dict(
                base,
                kind="candidate",
                run_id=run,
                record_id=rid,
                parent_id=f"internal/{domain}/prep",
                protocol="geometric_proposal",
                bias="proposal",
                continuous=False,
                frame_steps=[],
                representation="CA",
                run_log="candidates.csv",
                data_path=raw.as_posix(),
                source_sha256=hashes[raw.as_posix()],
                array_key="ca_xyz",
                offset=i,
                frames=1,
                coordinate_unit="nm",
                valid_structure=not reason,
                rejection_reason=reason,
            )
        )
        if key not in md:
            continue
        branch = md[key]
        steps = branch["steps"]
        if steps not in (0, 100, 200):
            raise ValueError(f"Unexpected MD length: {key}, {steps}")
        file = folder / f"md_{i:02d}.npz"
        error = branch["error"] or reason
        if steps:
            if not _geometry(_load(out / file, steps // 20, n)):
                error = error or "ca_geometry"
            hashes[file.as_posix()] = sha256((out / file).read_bytes()).hexdigest()
        else:
            error = error or "no_frames"
        segments.append(
            dict(
                base,
                kind="segment" if steps else "run",
                run_log="paths.csv",
                representation="CA" if steps else "accounting",
                run_id=rid,
                record_id=rid + "/md",
                parent_id=rid,
                protocol="short_md",
                precision="single",
                integrator="LangevinMiddle",
                bias="selected_start",
                velocity_seed=branch["velocity_seed"],
                wall_s=branch["wall_s"],
                cpu_core_s=branch["cpu_s"],
                failure_count=int(bool(error)),
                continuous=steps > 0,
                steps=steps,
                frame_steps=list(range(20, steps + 1, 20)),
                frame_axis="step" if steps else None,
                time_unit="ps" if steps else None,
                segment_start_ps=0.04 if steps else None,
                segment_end_ps=steps * 0.002 if steps else None,
                timestep_ps=0.002 if steps else None,
                save_interval_ps=0.04 if steps else None,
                source_sha256=hashes.get(file.as_posix()),
                data_path=file.as_posix() if steps else None,
                array_key="ca_xyz" if steps else None,
                offset=0,
                frames=steps // 20,
                coordinate_unit="nm" if steps else None,
                valid_structure=not error,
                rejection_reason=error,
            )
        )

    if choices.keys() - seen:
        raise ValueError("Unknown proposal referenced by selection")
    manifest = sha256(json.dumps(hashes, sort_keys=True).encode()).hexdigest()
    for row in proposals + segments:
        row["manifest_id"] = manifest
    table = pa.Table.from_pylist(proposals, schema=SCHEMA)
    # Retain numerical diagnostics from all proposal methods, including sparse fields.
    for name in sorted({k for row in candidates for k in row} - set(SCHEMA.names)):
        table = table.append_column(name, pa.array([row.get(name) for row in candidates]))
    schema = SCHEMA.append(pa.field("steps", pa.int64()))
    pq.write_table(table, destination / "proposals.parquet")
    pq.write_table(pa.Table.from_pylist(segments, schema=schema), destination / "segments.parquet")
