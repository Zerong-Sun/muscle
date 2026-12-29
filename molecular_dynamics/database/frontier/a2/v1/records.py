"""A2 v1. Only explicitly observed, source-backed quantities can enable a loss."""

import hashlib
import json
import math
from collections import defaultdict

import pyarrow as pa

from . import sources

FLAGS = ("valid_structure", "valid_population", "valid_time", "valid_force")
CONDITION = (
    "temperature_K",
    "temperature_role",
    "ph",
    "ligand",
    "assembly",
    "solvent",
    "protocol",
    "force_field",
    "integrator",
)
GROUPS = {
    pa.string(): """
    record_id source kind domain sequence_hash sequence chain parent_structure family topology
    condition_id temperature_role ligand assembly license version split method root_id run_id
    parent_id protocol bias force_field integrator solvent rejection_reason weight_type
    weight_source state_definition entry_state exit_state data_path array_key source_sha256
    coordinate_unit run_log training_batch visibility manifest_id path_weight_evidence
    box_ref topology_ref precision energy_ref energy_unit force_ref force_unit checkpoint
    currency time_scope time_unit representation frame_axis
    """.split(),
    pa.float64(): """
    temperature_K ph timestep_ps save_interval_ps segment_start_ps segment_end_ps
    transition_time_ps weight weight_error path_weight cpu_core_s gpu_device_s wall_s amount
    """.split(),
    pa.int64(): "seed velocity_seed offset frames failure_count".split(),
    pa.bool_(): [
        *FLAGS,
        "ph_missing",
        "temperature_missing",
        "ligand_missing",
        "assembly_missing",
        "continuous",
        "censored",
        "proposal_probability_known",
        "all_atoms",
        "recomputed",
        "valid_contacts",
    ],
    pa.list_(pa.int64()): ["frame_steps"],
    pa.list_(pa.string()): ["residue_map"],
}
SCHEMA = pa.schema(
    [(k, t) for t, keys in GROUPS.items() for k in keys],
    metadata={b"schema": b"dynamic-evidence-v1"},
)


def digest(value):
    return hashlib.sha256(json.dumps(value, sort_keys=True, allow_nan=False).encode()).hexdigest()


def condition_id(row):
    # Missing conditions must never turn into a join key, even within a source.
    if any(row[k] is None for k in CONDITION):
        return None
    return digest([row[k] for k in CONDITION])


def enrich(raw, inputs, manifest_id):
    if unknown := raw.keys() - set(SCHEMA.names):
        raise ValueError(f"unmapped source columns {unknown}")
    row = dict.fromkeys(SCHEMA.names)
    row.update(raw)
    steps = row["frame_steps"]
    contacts = row["kind"] == "contacts"
    has_ca = row["coordinate_unit"] is not None
    row.update(
        temperature_role="initial_velocity" if row["domain"] == "villin" else "target",
        temperature_K=float(row["temperature_K"]),
        ph_missing=True,
        temperature_missing=False,
        ligand_missing=True,
        assembly_missing=True,
        # These sources were explored in earlier work. None is a novel holdout.
        split="regression",
        visibility="evaluator_regression",
        manifest_id=manifest_id,
        source_sha256=inputs[row["data_path"]],
        representation="contact_bits" if contacts else ("CA" if has_ca else "accounting"),
        valid_contacts=contacts,
        all_atoms=False,
        recomputed=False,
        frame_axis="saved_index" if contacts else ("step" if steps else None),
        time_unit="ps" if steps else None,
        time_scope="within_segment" if row["valid_time"] else None,
        weight_source=row["array_key"].removesuffix("_xyz") + "_weights"
        if row["weight_type"]
        else None,
        proposal_probability_known=False if row["kind"] in ("candidate", "placed") else None,
        failure_count=int(bool(row["rejection_reason"])) if row["kind"] == "run" else None,
    )
    if steps:
        tick = row["save_interval_ps"] if contacts else row["timestep_ps"]
        row.update(segment_start_ps=steps[0] * tick, segment_end_ps=steps[-1] * tick)
    row["condition_id"] = condition_id(row)
    return row


def validate(rows):
    """Semantic checks on the *decoded* table, before any split or loss selection."""
    by_id = {r["record_id"]: r for r in rows}
    if not rows or len(by_id) != len(rows):
        raise ValueError("empty table or duplicate record")
    groups, billed, weights = {}, set(), defaultdict(float)
    for r in rows:
        rid = r["record_id"]

        def require(ok, rule, rid=rid):
            if not ok:
                raise ValueError(f"{rule} at {rid}")

        require(set(r) == set(SCHEMA.names), "schema")
        require(all(type(r[k]) is bool for k in FLAGS), "loss mask")
        require(
            all(
                r[k]
                for k in (
                    "record_id",
                    "root_id",
                    "run_id",
                    "sequence",
                    "source",
                    "version",
                    "split",
                    "parent_structure",
                    "chain",
                    "run_log",
                    "data_path",
                    "source_sha256",
                    "manifest_id",
                )
            ),
            "missing identity",
        )
        for k in ("root_id", "run_id", "sequence_hash", "parent_structure", "family", "topology"):
            if r[k] is None:
                continue
            group = (k, r[k])
            require(groups.setdefault(group, r["split"]) == r["split"], "split leakage")
        require(
            hashlib.sha256(r["sequence"].encode()).hexdigest() == r["sequence_hash"]
            and len(set(r["residue_map"])) == len(r["residue_map"]) == len(r["sequence"]),
            "sequence map",
        )
        for key, flag in (
            ("temperature_K", "temperature"),
            ("ph", "ph"),
            ("assembly", "assembly"),
            ("ligand", "ligand"),
        ):
            require((r[key] is None) == r[flag + "_missing"], "missing condition flag")
        if r["source"] == "sampling":
            expected_temp = int(rid.split("/")[2])
        else:
            expected_temp = 300 if r["domain"] == "villin" else 320
        require(r["temperature_K"] == expected_temp, "temperature")
        require(r["condition_id"] == condition_id(r), "condition join")
        if parent := r["parent_id"]:
            require(parent in by_id, "missing parent")
            p = by_id[parent]
            require(
                all(
                    p[k] == r[k]
                    for k in (
                        "split",
                        "root_id",
                        "sequence_hash",
                        "source",
                        "temperature_K",
                        "temperature_role",
                        "ph",
                        "assembly",
                        "ligand",
                        "solvent",
                        "force_field",
                        "integrator",
                    )
                ),
                "lineage mismatch",
            )
            visited = {rid}
            while parent:
                require(parent in by_id and parent not in visited, "invalid ancestry")
                visited.add(parent)
                parent = by_id[parent]["parent_id"]

        kind = r["kind"]
        ca = kind in ("candidate", "placed", "preparation", "pilot", "segment", "reference")
        require(ca or kind in ("contacts", "run"), "unknown kind")
        require(r["coordinate_unit"] == ("nm" if ca else None), "coordinate unit")
        require(r["valid_contacts"] == (kind == "contacts"), "contact flag")
        require(r["valid_structure"] == (ca and r["rejection_reason"] is None), "structure")
        require(
            r["frames"] >= 0
            and r["offset"] >= 0
            and (
                (kind == "run" and r["frames"] == 0)
                or (kind != "run" and r["frames"] > 0 and r["array_key"])
            ),
            "frame location",
        )
        require(not r["valid_population"] and not r["valid_force"], "unsupported weight or force")
        require(
            r["transition_time_ps"] is None
            and r["entry_state"] is None
            and r["exit_state"] is None
            and r["censored"] is None,
            "unobserved transition",
        )
        require(
            r["valid_time"] == (kind in ("segment", "reference") and not r["rejection_reason"]),
            "time flag",
        )
        require(r["continuous"] == (kind in ("segment", "reference", "contacts")), "continuity")
        if r["valid_time"]:
            require(
                r["bias"] == "unbiased"
                and r["continuous"]
                and r["integrator"]
                and r["force_field"]
                and r["velocity_seed"] is not None
                and r["time_scope"] == "within_segment",
                "invalid clock",
            )
        steps = r["frame_steps"]
        require(
            bool(steps) == (r["continuous"] or kind in ("preparation", "pilot")),
            "missing frame index",
        )
        if steps:
            require(
                len(steps) == r["frames"]
                and steps[0] >= 0
                and all(y > x for x, y in zip(steps, steps[1:], strict=False)),
                "frame order",
            )
            contacts = kind == "contacts"
            tick = 1000.0 if contacts else sources.STEP_PS
            require(
                r["time_unit"] == "ps"
                and r["timestep_ps"] == (0.004 if contacts else tick)
                and r["frame_axis"] == ("saved_index" if contacts else "step"),
                "clock unit",
            )
            require(
                r["segment_start_ps"] == steps[0] * tick
                and r["segment_end_ps"] == steps[-1] * tick,
                "time bounds",
            )
            if r["continuous"]:
                require(
                    len(steps) >= 2
                    and r["save_interval_ps"] is not None
                    and all(
                        (y - x) * tick == r["save_interval_ps"]
                        for x, y in zip(steps, steps[1:], strict=False)
                    ),
                    "cadence",
                )
        if kind == "segment":
            require(r["weight_type"] == "branch_estimator" and 0 <= r["weight"] <= 1, "weight")
            weights[r["run_id"]] += r["weight"]
        if r["wall_s"] is not None:
            require(r["run_id"] not in billed and 0 <= r["wall_s"] < math.inf, "duplicate cost")
            billed.add(r["run_id"])
    if any(not math.isclose(w, 1.0, abs_tol=1e-6) for w in weights.values()):
        raise ValueError("branch weights do not sum to one")
