"""Check full GH6 AF2 outputs and compare supported local cores with PDB 4A05."""

import argparse
import json
from hashlib import sha256
from pathlib import Path

import numpy as np
from Bio.PDB import MMCIFParser, PDBParser
from Bio.SeqUtils import seq1
from build_dataset import digest
from verify_dataset import require


def alpha_carbon(chain, offset=0):
    return {
        residue.id[1] + offset: residue["CA"]
        for residue in chain
        if residue.id[0] == " "
        and residue.id[2] == " "
        and "CA" in residue
        and (residue["CA"].occupancy or 0.0) > 0
    }


def load_tasks(run, crosswalk, crosswalk_sha, coordinate_sha):
    manifest_path, results_path = run / "input_manifest.json", run / "pilot_results.json"
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    result = json.loads(results_path.read_text(encoding="utf-8"))
    require(result["msa_input_manifest_sha256"] == digest(manifest_path), "AF2 input hash differs")
    require(manifest["coordinate_crosswalk_sha256"] == crosswalk_sha, "GH6 crosswalk hash differs")
    require(
        result["completed"] == result["attempted"] == len(manifest["tasks"]),
        f"{run}: incomplete predictions",
    )
    require(
        result["snapshot_manifest_sha256"] == manifest["frozen_snapshot_manifest_sha256"],
        "Snapshot hashes differ",
    )
    require(
        {entry["task"] for entry in result["tasks"]} == manifest["tasks"].keys(),
        f"{run}: target membership differs",
    )
    tasks = {}
    for entry in result["tasks"]:
        name = entry["task"]
        target = run / name
        source = manifest["tasks"][name]
        for file, expected in entry["artifacts_sha256"].items():
            require(digest(target / file) == expected, f"{file}: AF2 result changed")
        structure = PDBParser(QUIET=True).get_structure(name, target / "unrelaxed.pdb")
        chain = structure[0]["A"]
        residues = list(chain.get_residues())
        sequence = seq1("".join(r.resname for r in residues))
        expected_sha = source["sequence_sha256"]
        require(
            entry["sequence_sha256"] == expected_sha
            and len(sequence) == 464
            and sha256(sequence.encode("ascii")).hexdigest() == expected_sha,
            f"{name}: full assayed chain checksum differs",
        )
        confidence = json.loads((target / "confidence.json").read_text(encoding="utf-8"))
        plddt = np.asarray(confidence["plddt"])
        pae = np.asarray(confidence["pae"])
        predicted_ca = alpha_carbon(chain)
        require(
            plddt.shape == (464,)
            and pae.shape == (464, 464)
            and np.isfinite(plddt).all()
            and np.isfinite(pae).all()
            and np.all((plddt >= 0) & (plddt <= 100))
            and np.all(pae >= 0)
            and set(predicted_ca) == set(range(1, 465))
            and np.max(np.abs(plddt - [predicted_ca[i].bfactor for i in range(1, 465)])) < 0.011,
            f"{name}: coordinates and confidence arrays differ",
        )
        support = np.asarray(source["homolog_support_per_query_residue"]) > 0
        record = crosswalk[name]
        require(record["cif_sha256"] == coordinate_sha, f"{name}: parent crosswalk differs")
        aligned = set(record["equal_residue_ca_query_indices_1based"])
        same = {position for position in aligned if support[position - 1]}
        confident = {position for position in same if plddt[position - 1] >= 70}
        require(confident and support.shape == plddt.shape, f"{name}: no mapped core support")
        selected, uncovered = np.array(sorted(confident)) - 1, np.flatnonzero(~support)
        sym = (pae[np.ix_(selected, uncovered)] + pae[np.ix_(uncovered, selected)].T) / 2
        tasks[name] = (
            predicted_ca,
            confident,
            {
                "construct_id": entry["construct_id"],
                "sequence_sha256": expected_sha,
                "predicted_positions": len(predicted_ca),
                "profile_supported_positions": int(support.sum()),
                "matching_reference_ca": len(aligned),
                "profile_supported_matching_ca": len(same),
                "confident_supported_matching_ca": len(confident),
                "support_mean_plddt": float(plddt[support].mean()),
                "outside_support_mean_plddt": float(plddt[~support].mean()),
                "median_symmetric_pae_confident_core_to_uncovered_angstrom": float(np.median(sym)),
                "inference_seconds": entry["inference_seconds"],
                "mean_plddt": entry["plddt_mean"],
                "ptm": entry["ptm"],
                "full_chain_plddt_ge_70": int((plddt >= 70).sum()),
                "peak_rss_bytes": entry["peak_rss_bytes"],
            },
        )
    return tasks


def root_mean_square_distance(predicted, reference, positions):
    p = np.asarray([predicted[i].coord for i in positions], dtype=np.float64)
    r = np.asarray([reference[i].coord for i in positions], dtype=np.float64)
    p -= p.mean(axis=0)
    r -= r.mean(axis=0)
    u, _, vt = np.linalg.svd(p.T @ r)
    correction = np.diag([1.0, 1.0, np.sign(np.linalg.det(u @ vt))])
    difference = p @ u @ correction @ vt - r
    return float(np.linalg.norm(difference) / np.sqrt(len(positions)))


def compare(tasks, reference):
    positions = sorted(set.intersection(*(t[1] for t in tasks.values())))
    require(
        len(positions) >= 3 and set(positions) <= reference.keys(),
        "Not enough comparable C-alpha to rigidly align",
    )
    return {
        "common_ca_count": len(positions),
        "common_supported_core_ca_rmsd_angstrom": {
            name: root_mean_square_distance(ca, reference, positions)
            for name, (ca, _, _) in tasks.items()
        },
    }


def main(root, run, reference_run=None):
    family = root / "structure-pilot-audit" / "gh6-msa"
    crosswalk_path = family / "4A05_coordinate_crosswalk.json"
    crystal_path = family / "public-reference" / "4A05.cif"
    crosswalk = json.loads(crosswalk_path.read_text(encoding="utf-8"))
    crystal_sha, crosswalk_sha = digest(crystal_path), digest(crosswalk_path)
    crystal = MMCIFParser(QUIET=True, auth_chains=False, auth_residues=False).get_structure(
        "4A05", crystal_path
    )
    reference = alpha_carbon(crystal[0]["A"], offset=94)
    require(len(reference) == 360, "Unexpected 4A05 reference alpha-carbon count")
    tasks = load_tasks(run, crosswalk, crosswalk_sha, crystal_sha)
    pair = compare(tasks, reference)
    metadata = {
        "views_manifest_sha256": digest(root / "views" / "views_manifest.json"),
        "input_manifest_sha256": digest(run / "input_manifest.json"),
        "pilot_results_sha256": digest(run / "pilot_results.json"),
        "coordinate_crosswalk_sha256": crosswalk_sha,
        "reference_mmcif_sha256": crystal_sha,
        "reference_entry": "4A05",
        "reference_chain": "A",
        "reference_assayed_span_1based": [95, 458],
        "reference_ca": len(reference),
        "comparison_scope": "Same-sequence reference C-alpha with MSA support and pLDDT >= 70",
        **pair,
        "tasks": {key: values[2] for key, values in tasks.items()},
    }
    if reference_run:
        controls = load_tasks(reference_run, crosswalk, crosswalk_sha, crystal_sha)
        require(not tasks.keys() & controls.keys(), "Comparison run already included a new target")
        metadata["joint_comparison"] = compare({**controls, **tasks}, reference)
        metadata["joint_comparison"]["comparison_run_results_sha256"] = digest(
            reference_run / "pilot_results.json"
        )
    path = run / "core_quality.json"
    path.write_text(json.dumps(metadata, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(json.dumps({**pair, "tasks": metadata["tasks"]}, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("training_root", type=Path)
    parser.add_argument("run_directory", type=Path)
    parser.add_argument("--comparison-run", type=Path)
    args = parser.parse_args()
    main(args.training_root, args.run_directory, args.comparison_run)
