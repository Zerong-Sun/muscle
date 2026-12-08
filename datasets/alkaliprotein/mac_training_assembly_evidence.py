"""Reconcile known human insulin A/B reference assemblies with the assay evidence."""

import argparse
import csv
import json
from pathlib import Path

from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from build_report_views import digest
from mac_training_baselines import read_table
from mac_training_reference_catalogue import polymer_chains
from verify_dataset import require

WORK = Path(__file__).resolve().parents[2] / "outputs/alkali-mac-training"
EXPECTED_CONNECTIVITY = {(("A", 6), ("A", 11)), (("A", 7), ("B", 7)), (("A", 20), ("B", 19))}
PATENT = "https://patents.google.com/patent/US20260216297A1/en"


def deposited_evidence(path, sequences):
    cif = MMCIF2Dict(str(path))
    polymers = polymer_chains(cif)
    roles = {asym: sequences[seq] for asym, seq in polymers.items() if seq in sequences}
    require(set(roles.values()) == {"A", "B"}, "Deposited polymers do not match both assay chains")
    bond_fields = (
        "conn_type_id",
        "ptnr1_label_asym_id",
        "ptnr1_label_seq_id",
        "ptnr2_label_asym_id",
        "ptnr2_label_seq_id",
    )
    recorded = set()
    for kind, a, pos_a, b, pos_b in zip(
        *(cif[f"_struct_conn.{k}"] for k in bond_fields), strict=True
    ):
        if kind != "disulf" or a not in roles or b not in roles:
            continue
        recorded.add(tuple(sorted(((roles[a], int(pos_a)), (roles[b], int(pos_b))))))
    require(recorded == EXPECTED_CONNECTIVITY, f"Unexpected mapped connectivity in {path.name}")
    fields = ("id", "details", "oligomeric_details", "oligomeric_count")
    assemblies = [
        dict(zip(fields, row, strict=True))
        for row in zip(*(cif[f"_pdbx_struct_assembly.{key}"] for key in fields), strict=True)
    ]
    return {
        "pdb_id": path.stem,
        "mmcif_sha256": digest(path),
        "published_url": f"https://www.rcsb.org/structure/{path.stem}",
        "exact_assay_role_by_deposited_chain": roles,
        "disulfides_in_assay_coordinates": sorted(recorded),
        "reported_method": cif["_exptl.method"],
        "assemblies": assemblies,
        "crystallization_ph": cif.get("_exptl_crystal_grow.pH", []),
        "nmr_sample_ph": cif.get("_pdbx_nmr_exptl_sample_conditions.pH", []),
        "explicit_zinc_in_atoms": "ZN" in cif.get("_atom_site.label_comp_id", []),
        "admitted_role": "exact_chain_and_connectivity_reference",
    }


def run(views, catalogue, queue, output):
    frozen_path = views / "views_manifest.json"
    manifest = json.loads(frozen_path.read_text(encoding="utf-8"))
    with queue.open(encoding="utf-8", newline="") as f:
        rows = [r for r in csv.DictReader(f) if r["model_route"] == "assembly_review_multimer"]
    (case,) = rows
    cid = case["construct_id"]
    (construct,) = [
        r for r in read_table(views, "constructs.csv", manifest) if r["construct_id"] == cid
    ]
    require(construct["construct_name"] == "Human insulin API", "Unexpected assembly task")
    obs = [
        r
        for r in read_table(views, "observations.csv", manifest)
        if r["construct_id"] == cid and r["model_eligible"] == "true"
    ]
    chains = json.loads(construct["chains_json"])
    require(
        len(chains) == 2
        and {r["chain_role"] for r in chains} == {"A", "B"}
        and all(r["copy_number"] == "1" for r in chains),
        "Assay molecule differs from A1B1",
    )
    sequences = {row["sequence"]: row["chain_role"] for row in chains}
    results = [deposited_evidence(catalogue / f"{pdb}.cif", sequences) for pdb in ("2JV1", "1TRZ")]
    report = {
        "views_manifest_sha256": digest(frozen_path),
        "queue_sha256": digest(queue),
        "construct_id": cid,
        "queue_rank": case["pilot_rank"],
        "publication": PATENT,
        "assay_chain_identity": {row["chain_role"]: row["sequence_sha256"] for row in chains},
        "reviewed_obs_by_endpoint": sorted({r["task_id"] for r in obs}),
        "eligible_observations": len(obs),
        "study_count": len({r["study_id"] for r in obs}),
        "reference_models": results,
        "assayed_material_evidence": "The assay records describe solubilized API and the later "
        "formulated readout. The source does not provide a measured oligomer distribution for the "
        "registered pretreatment rows or a linked coordinate deposition.",
        "prediction_policy": "Use the deposited assemblies as topology/geometry references. A "
        "formulation-specific assembly awaits direct sample-state evidence.",
        "disposition": "assay_specific_assembly_unresolved",
    }
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--views", type=Path, default=WORK / "views")
    parser.add_argument("--catalogue", type=Path, default=WORK / "structure-catalogue/mmcif")
    parser.add_argument(
        "--queue", type=Path, default=WORK / "structure/structure_pilot_manifest.csv"
    )
    parser.add_argument(
        "--output", type=Path, default=WORK / "structure-pilot-audit/assembly_evidence.json"
    )
    args = parser.parse_args()
    run(args.views, args.catalogue, args.queue, args.output)
