"""Verify GH13 pilot results and evaluate confidence-masked Cα correspondence."""

import argparse
import json
import subprocess
import sys
from hashlib import sha256
from pathlib import Path

import numpy as np
from Bio import SeqIO
from Bio.PDB import MMCIFParser, PDBParser
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from Bio.SeqUtils import seq1
from build_dataset import digest
from mac_training_gh6_qc import alpha_carbon, root_mean_square_distance
from mac_training_gh13_msa import CIF_SHA
from mac_training_gh13_natural_msa import stable_residue_pairs
from verify_dataset import require

THRESHOLD = 70
AMY707_REFERENCE_SHA = "029067b31ddb2c24cb27b703029b8544d371cca119e324fc4890e17e7f5879df"
AMY707_PATENT_FAA_SHA = "a7ddeff920a5943826f507652adce0a905fb60067de587544600e290c1c21c9f"
AMY707_UNIPROT_RECORD_SHA = "6223d9630c532ed2bd192bca99cc788fdb4ff13c346e5b4010388be1f5ed0957"


def read_json(path):
    return json.loads(path.read_text(encoding="utf-8"))


def load_run(root, run):
    manifest, results = (
        read_json(run / "input_manifest.json"),
        read_json(run / "pilot_results.json"),
    )
    view_hash = digest(root / "views/views_manifest.json")
    require(
        manifest["views_manifest_sha256"] == view_hash
        and results["msa_input_manifest_sha256"] == digest(run / "input_manifest.json")
        and results["snapshot_manifest_sha256"] == manifest["frozen_snapshot_manifest_sha256"]
        and results["completed"] == results["attempted"] == len(manifest["tasks"])
        and {row["task"] for row in results["tasks"]} == manifest["tasks"].keys(),
        "GH13 pilot provenance or structure count differs",
    )
    return manifest, results, view_hash


def verified_structure(run, entry, item):
    name = entry["task"]
    folder = run / name
    for file, expected in entry["artifacts_sha256"].items():
        require(digest(folder / file) == expected, f"{name}/{file}: changed result")
    chain = PDBParser(QUIET=True).get_structure(name, folder / "unrelaxed.pdb")[0]["A"]
    sequence = seq1("".join(residue.resname for residue in chain.get_residues()))
    length = item["query_residues"]
    require(
        len(sequence) == length
        and sha256(sequence.encode("ascii")).hexdigest()
        == item["sequence_sha256"]
        == entry["sequence_sha256"]
        and item["construct_id"] == entry["construct_id"],
        f"{name}: predicted construct or full assay chain differs",
    )
    confidence = read_json(folder / "confidence.json")
    plddt, pae = np.asarray(confidence["plddt"]), np.asarray(confidence["pae"])
    ca = alpha_carbon(chain)
    require(
        set(ca) == set(range(1, length + 1))
        and plddt.shape == (length,)
        and np.all(np.isfinite(plddt) & (plddt >= 0) & (plddt <= 100))
        and pae.shape == (length, length)
        and np.all(np.isfinite(pae) & (pae >= 0))
        and np.allclose([ca[i].bfactor for i in range(1, length + 1)], plddt, atol=0.011, rtol=0),
        f"{name}: invalid Cα coordinates or confidence arrays",
    )
    return sequence, ca, plddt, pae


def quality_report(root, run, entry, item, dssp):
    name = entry["task"]
    folder = run / name
    output = root / "structure-qc" / f"current-{name}"
    script = Path(__file__).parent / "mac_training_structure_qc.py"
    execution = subprocess.run(
        [
            sys.executable,
            script,
            "predicted",
            "--coordinates",
            folder / "unrelaxed.pdb",
            "--confidence",
            folder / "confidence.json",
            "--pae",
            folder / "confidence.json",
            "--dssp",
            dssp,
            "--output",
            output,
            "--sequence-sha256",
            item["sequence_sha256"],
            "--source",
            "colabfold",
        ],
        check=False,
    )
    if execution.returncode:
        return {"predicted_qc_status": "failed", "predicted_qc_exit_code": execution.returncode}
    report_path = output / "confidence_sensitivity.json"
    report = read_json(report_path)
    require(
        report["coordinate_sha256"] == entry["artifacts_sha256"]["unrelaxed.pdb"]
        and report["confidence_json_sha256"] == entry["artifacts_sha256"]["confidence.json"],
        f"{name}: masked geometry report differs from the pilot checksums",
    )
    return {
        "predicted_qc_status": "verified",
        "predicted_qc_report": str(report_path.resolve()),
        "predicted_qc_sha256": digest(report_path),
    }


def amy707_exact_parent(directory):
    """Check the 1WP6 polymer against the patent WT and annotated mature accession."""
    cif = directory / "1WP6.cif"
    fasta = directory / "Amy707_patent_WT_SEQ_ID_1.fasta"
    protein = directory / "P19571.gp"
    require(
        digest(cif) == AMY707_REFERENCE_SHA
        and digest(fasta) == AMY707_PATENT_FAA_SHA
        and digest(protein) == AMY707_UNIPROT_RECORD_SHA,
        "Amy707 WT reference evidence differs",
    )
    native = str(SeqIO.read(fasta, "fasta").seq)
    record = SeqIO.read(protein, "genbank")
    (feature,) = [f for f in record.features if f.qualifiers.get("region_name") == ["Mature chain"]]
    prefix = "_pdbx_poly_seq_scheme."
    data = MMCIF2Dict(str(cif))
    polymer = seq1(
        "".join(
            symbol
            for chain, symbol in zip(data[prefix + "asym_id"], data[prefix + "mon_id"], strict=True)
            if chain == "A"
        )
    )
    require(
        len(native) == 485 and native == polymer == str(feature.extract(record.seq)),
        "Amy707 native sequence differs",
    )
    return native, {
        "pdb_id": "1WP6",
        "chain": "A",
        "pdb_sha256": AMY707_REFERENCE_SHA,
        "patent_protein_seq_id": 1,
        "patent_protein_fasta_sha256": AMY707_PATENT_FAA_SHA,
        "versioned_reference_accession": record.id,
        "reference_record_sha256": AMY707_UNIPROT_RECORD_SHA,
        "mature_reference_residues_1based": [
            int(feature.location.start) + 1,
            int(feature.location.end),
        ],
        "mature_chain_length": len(native),
        "mature_chain_sha256": sha256(native.encode("ascii")).hexdigest(),
        "coordinate_reference_role": "independent native WT comparator for same-residue geometry",
        "pdb_url": "https://www.rcsb.org/structure/1WP6",
        "patent_source_url": "https://patents.google.com/patent/US20210189363A1/en",
        "independent_publication_url": "https://pubmed.ncbi.nlm.nih.gov/15518553/",
    }


def main(root, run, dssp, reference_role, paired_run=None):
    manifest, results, view_hash = load_run(root, run)
    is_amyk38 = reference_role == "amyk38"
    ref_evidence = None
    if is_amyk38:
        reference = root / "structure/mmcif/1UD2.cif"
        reference_id, reference_sha = "1UD2", CIF_SHA
    else:
        ref_dir = root / "structure-pilot-audit/gh13-natural-references"
        ref_seq, ref_evidence = amy707_exact_parent(ref_dir)
        reference = ref_dir / "1WP6.cif"
        reference_id, reference_sha = "1WP6", AMY707_REFERENCE_SHA
    require(digest(reference) == reference_sha, "Reference coordinates checksum differs")
    chain_ref = MMCIFParser(QUIET=True, auth_chains=False, auth_residues=False).get_structure(
        reference_id, reference
    )[0]["A"]
    reference_ca = alpha_carbon(chain_ref)
    if is_amyk38:
        ref_seq = seq1("".join(residue.resname for residue in chain_ref.get_residues()))
    require(
        all(seq1(atom.get_parent().resname) == ref_seq[i - 1] for i, atom in reference_ca.items()),
        "Reference observed residue disagrees with the native sequence",
    )
    reports, mappings = {}, {}
    for row in results["tasks"]:
        name = row["task"]
        item = manifest["tasks"][name]
        seq, ca, plddt, pae = verified_structure(run, row, item)
        support = np.asarray(item["homolog_support_per_query_residue"]) > 0
        confident = plddt >= THRESHOLD
        profile = support.copy()
        if not is_amyk38:
            first, last = manifest["pfam_gathering_cutoff_hits"]["PF00128.32"][name]
            profile[: first - 1] = False
            profile[last:] = False
        pairs = (
            [(i, i) for i in range(len(seq))]
            if is_amyk38
            else stable_residue_pairs(seq, ref_seq)[0]
        )
        mappings[name] = {
            j + 1: ca[i + 1]
            for i, j in pairs
            if j + 1 in reference_ca and seq[i] == ref_seq[j] and profile[i] and confident[i]
        }
        core_idx, outside_idx = np.flatnonzero(profile & confident), np.flatnonzero(~profile)
        sym = (pae[np.ix_(core_idx, outside_idx)] + pae[np.ix_(outside_idx, core_idx)].T) / 2
        reports[name] = {
            "construct_id": item["construct_id"],
            "pilot_rank": item["pilot_rank"],
            "sequence_sha256": item["sequence_sha256"],
            "query_residues": len(seq),
            "ca_positions": len(ca),
            "inference_seconds": row["inference_seconds"],
            "peak_rss_bytes": row["peak_rss_bytes"],
            "ptm": row["ptm"],
            "mean_plddt": float(plddt.mean()),
            "full_chain_plddt_ge_70": int(confident.sum()),
            "profile_supported_positions": int(profile.sum()),
            "profile_supported_plddt_ge_70": int((profile & confident).sum()),
            "same_residue_confident_reference_ca": len(mappings[name]),
            "median_symmetric_pae_confident_core_to_outside_A": float(np.median(sym))
            if sym.size
            else None,
            "site_169_plddt": float(plddt[168]) if name == "AmyK38_Y169P" else None,
            **quality_report(root, run, row, item, dssp),
        }
    common = sorted(set.intersection(*(set(mapping) for mapping in mappings.values())))
    for name, mapping in mappings.items():
        positions = sorted(mapping)
        reports[name]["same_residue_confident_reference_positions_1based"] = positions
        reports[name]["individual_core_ca_rmsd_A"] = (
            root_mean_square_distance(mapping, reference_ca, positions)
            if len(positions) >= 3
            else None
        )
        reports[name]["common_core_ca_rmsd_A"] = (
            root_mean_square_distance(mapping, reference_ca, common) if len(common) >= 3 else None
        )
    report = {
        "views_manifest_sha256": view_hash,
        "input_manifest_sha256": digest(run / "input_manifest.json"),
        "pilot_results_sha256": digest(run / "pilot_results.json"),
        "reference_mmcif_sha256": reference_sha,
        "reference_entry": reference_id,
        "reference_chain": "A",
        "reference_role": "exact experimental WT parent",
        "exact_wt_anchor_available": True,
        "reference_total_ca": len(reference_ca),
        "reference_evidence": ref_evidence,
        "common_ca_count": len(common),
        "common_ca_reference_positions_1based": common,
        "comparison_scope": "same-residue MSA-supported core and pLDDT >= 70",
        "tasks": reports,
    }
    if paired_run is not None:
        require(is_amyk38, "Paired pilot comparison requires the common exact AmyK38 parent")
        other_manifest, other_results, _ = load_run(root, paired_run)
        pair_maps = dict(mappings)
        for entry in other_results["tasks"]:
            name = entry["task"]
            require(name not in pair_maps, "Paired run repeats the current model")
            item = other_manifest["tasks"][name]
            seq, ca, pl, _ = verified_structure(paired_run, entry, item)
            support = item["homolog_support_per_query_residue"]
            pair_maps[name] = {
                i + 1: ca[i + 1]
                for i in range(len(seq))
                if support[i]
                and pl[i] >= THRESHOLD
                and seq[i] == ref_seq[i]
                and i + 1 in reference_ca
            }
        shared = sorted(set.intersection(*(set(mapping) for mapping in pair_maps.values())))
        report["paired_amyK38_comparison"] = {
            "seed_only_pilot_results_sha256": digest(paired_run / "pilot_results.json"),
            "common_ca_count": len(shared),
            "common_ca_reference_positions_1based": shared,
            "common_core_ca_rmsd_A": {
                name: root_mean_square_distance(mapping, reference_ca, shared)
                if len(shared) >= 3
                else None
                for name, mapping in pair_maps.items()
            },
        }
    target = run / "core_quality.json"
    target.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(json.dumps(report, indent=2, allow_nan=False))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("training_root", type=Path)
    parser.add_argument("run_directory", type=Path)
    parser.add_argument("--dssp", type=Path, required=True)
    parser.add_argument("--reference-role", choices=("amyk38", "amy707"), required=True)
    parser.add_argument("--paired-run", type=Path)
    args = parser.parse_args()
    main(args.training_root, args.run_directory, args.dssp, args.reference_role, args.paired_run)
