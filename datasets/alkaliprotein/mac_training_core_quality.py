"""Compare a predicted catalytic core with a mapped parent crystal structure."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
from Bio.Data.PDBData import protein_letters_3to1_extended
from Bio.PDB import MMCIFParser
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from build_report_views import digest
from mac_training_baselines import read_table
from mac_training_reference_catalogue import polymer_chains
from mac_training_structure_qc import confidence_arrays, prediction_coordinates, verify_sequence
from verify_dataset import require

PLDDT = 70.0


def read_json(path):
    return json.loads(path.read_text(encoding="utf-8"))


def rmsd(target, reference):
    if len(target) < 3:
        return None
    left = target - target.mean(axis=0)
    right = reference - reference.mean(axis=0)
    u, _, vt = np.linalg.svd(left.T @ right)
    rotation = u @ np.diag([1, 1, np.sign(np.linalg.det(u @ vt))]) @ vt
    return float(np.sqrt(np.mean(np.sum((left @ rotation - right) ** 2, axis=1))))


def experimental_coordinates(path, chain_id, sequence):
    parser = MMCIFParser(QUIET=True, auth_chains=False, auth_residues=False)
    structure = parser.get_structure(path.stem, str(path))
    coords = {}
    for residue in structure[0][chain_id]:
        _, position, insertion = residue.id
        if (
            insertion != " "
            or not 1 <= position <= len(sequence)
            or protein_letters_3to1_extended.get(residue.resname) != sequence[position - 1]
            or "CA" not in residue
            or (residue["CA"].occupancy or 0.0) <= 0
        ):
            continue
        coords[position - 1] = np.asarray(residue["CA"].coord, dtype=float)
    require(coords and np.isfinite(list(coords.values())).all(), "Invalid reference coordinates")
    return coords


def run(views, batch, reference, chain_id, anchor, start, output):
    frozen = read_json(views / "views_manifest.json")
    pilot = read_json(batch / "pilot_results.json")
    inputs = read_json(batch / "input_manifest.json")
    h = frozen["snapshot_manifest_sha256"]
    require(
        pilot["snapshot_manifest_sha256"] == inputs["frozen_snapshot_manifest_sha256"] == h,
        "Inputs and pilot differ from the frozen snapshots",
    )
    require(
        pilot["attempted"] == pilot["completed"] == len(inputs["tasks"]) and pilot["tasks"],
        "Pilot is incomplete",
    )
    desired = {anchor, *(r["construct_id"] for r in pilot["tasks"])}
    constructs = {
        r["construct_id"]: json.loads(r["chains_json"])
        for r in read_table(views, "constructs.csv", frozen)
        if r["construct_id"] in desired
    }
    require(
        constructs.keys() == desired and all(len(ch) == 1 for ch in constructs.values()),
        "Core comparison requires a single verified chain per construct",
    )

    crystal = polymer_chains(MMCIF2Dict(str(reference)))[chain_id]
    lo = start - 1
    hi = lo + len(crystal)
    require(
        start >= 1 and constructs[anchor][0]["sequence"][lo:hi] == crystal,
        "Parent polymer differs from the proposed experimental alignment span",
    )
    ca = experimental_coordinates(reference, chain_id, crystal)
    compare = {}
    for row in pilot["tasks"]:
        name, cid = row["task"], row["construct_id"]
        task = inputs["tasks"][name]
        chain = constructs[cid][0]
        sequence = chain["sequence"]
        verify_sequence(sequence, row["sequence_sha256"])
        require(
            row["sequence_sha256"] == chain["sequence_sha256"] == task["sequence_sha256"]
            and len(sequence) >= hi,
            f"{name}: invalid mapping to reference",
        )
        pdb = batch / name / "unrelaxed.pdb"
        confidence = pdb.with_name("confidence.json")
        for file in (pdb, confidence):
            require(
                digest(file) == row["artifacts_sha256"][file.name], f"Changed pilot file {file}"
            )
        support = np.asarray(task["homolog_support_per_query_residue"], dtype=int)
        require(
            support.shape == (len(sequence),)
            and (support >= 0).all()
            and int((support > 0).sum()) == task["homolog_covered_residues"],
            f"{name}: invalid seed support mask",
        )
        plddt, pae = confidence_arrays(confidence, None, len(sequence))
        require(pae is not None, "An explicit PAE matrix is required for the core audit")
        coords, bvalues = prediction_coordinates(pdb, "A", sequence)
        require(np.allclose(plddt, bvalues, rtol=0, atol=0.11), "pLDDT and coordinates disagree")
        equal = {pos for pos in ca if sequence[lo + pos] == crystal[pos]}
        support_equal = {pos for pos in equal if support[lo + pos] > 0}
        retained = {pos for pos in support_equal if plddt[lo + pos] >= PLDDT}
        row_summary = {
            "construct_id": cid,
            "predicted_positions": len(sequence),
            "profile_supported_positions": int((support > 0).sum()),
            "matching_reference_ca": len(equal),
            "profile_supported_matching_ca": len(support_equal),
            "confident_supported_matching_ca": len(retained),
            "support_mean_plddt": float(plddt[support > 0].mean()) if (support > 0).any() else None,
            "outside_support_mean_plddt": float(plddt[support == 0].mean())
            if (support == 0).any()
            else None,
        }
        core = np.array([lo + i for i in sorted(retained)], dtype=int)
        outside = np.flatnonzero(support == 0)
        if len(core) and len(outside):
            sym = np.maximum(pae, pae.T)
            row_summary["median_symmetric_pae_core_to_uncovered_A"] = float(
                np.median(sym[np.ix_(core, outside)])
            )
        compare[name] = (coords, retained, row_summary)
    common = sorted(set.intersection(*(retained for _, retained, _ in compare.values())))
    anchor_ca = np.asarray([ca[i] for i in common]).reshape((-1, 3))
    for coords, _, summary in compare.values():
        model_ca = coords[[lo + i for i in common]] if common else np.empty((0, 3))
        summary["common_supported_core_ca_rmsd_A"] = rmsd(model_ca, anchor_ca)
    result = {
        "views_manifest_sha256": digest(views / "views_manifest.json"),
        "input_manifest_sha256": digest(batch / "input_manifest.json"),
        "pilot_results_sha256": digest(batch / "pilot_results.json"),
        "reference_mmcif_sha256": digest(reference),
        "reference_entry": reference.stem,
        "reference_chain": chain_id,
        "reference_anchor_construct": anchor,
        "reference_assayed_span_1based": [start, hi],
        "reference_ca": len(ca),
        "comparison_scope": "same-residue core with seed support and pLDDT >= 70 in each pilot",
        "common_ca_count": len(common),
        "tasks": {name: s for name, (_, _, s) in compare.items()},
    }
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf-8")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("views", "batch", "reference", "output"):
        parser.add_argument(key, type=Path)
    parser.add_argument("--reference-chain", default="A")
    parser.add_argument("--anchor-construct", required=True)
    parser.add_argument("--assayed-start", type=int, default=1)
    args = parser.parse_args()
    run(
        args.views,
        args.batch,
        args.reference,
        args.reference_chain,
        args.anchor_construct,
        args.assayed_start,
        args.output,
    )
