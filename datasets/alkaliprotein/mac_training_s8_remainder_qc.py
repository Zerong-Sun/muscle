"""Check S8 mature-augmented AF2 outputs against their public alignment and core masks."""

import argparse
import json
from hashlib import sha256
from pathlib import Path

import numpy as np
from Bio.PDB import MMCIFParser, PDBParser
from Bio.SeqUtils import seq1
from build_report_views import digest
from mac_training_gh6_qc import alpha_carbon
from verify_dataset import require

FLOOR = 70


def read_json(path):
    return json.loads(path.read_text(encoding="utf-8"))


def region_metrics(plddt, support, mask):
    if not mask.any():
        return {"rows": 0, "mean_plddt": None, "n_plddt_ge_70": 0}
    return {
        "rows": int(mask.sum()),
        "mean_plddt": float(plddt[mask].mean()),
        "n_plddt_ge_70": int((plddt[mask] >= FLOOR).sum()),
        "median_homolog_rows": float(np.median(support[mask])),
    }


def kabsch(a, b):
    a = a - a.mean(axis=0)
    b = b - b.mean(axis=0)
    u, _, vt = np.linalg.svd(a.T @ b)
    rotation = u @ np.diag((1, 1, np.linalg.det(u @ vt))) @ vt
    return float(np.sqrt(np.mean(np.sum((a @ rotation - b) ** 2, axis=1))))


def load_references(root, crosswalk):
    parser = MMCIFParser(QUIET=True, auth_chains=False, auth_residues=False)
    result = {}
    for name, meta in crosswalk["references"].items():
        path = root / "public-reference" / f"{name}.cif"
        require(digest(path) == meta["coordinate_sha256"], f"{name}: public coordinates changed")
        result[name] = alpha_carbon(parser.get_structure(name, path)[0]["A"])
    return result


def score_reference(predicted, reference, mapping, sequence, core):
    pairs = [
        (i, j)
        for i, j in mapping
        if core[i - 1]
        and j in reference
        and sequence[i - 1] == seq1(reference[j].get_parent().resname)
    ]
    if len(pairs) < 3:
        return {"comparable_same_residue_ca": len(pairs), "rmsd_angstrom": None}
    a = np.asarray([predicted[i].coord for i, _ in pairs], dtype=float)
    b = np.asarray([reference[j].coord for _, j in pairs], dtype=float)
    return {"comparable_same_residue_ca": len(pairs), "rmsd_angstrom": kabsch(a, b)}


def check_task(folder, entry, task, seed_only, references, mappings):
    name = entry["task"]
    length = task["query_residues"]
    require(entry["construct_id"] == task["construct_id"], f"{name}: wrong construct")
    for artifact, expected in entry["artifacts_sha256"].items():
        require(digest(folder / artifact) == expected, f"{name}/{artifact}: digest differs")
    chain = PDBParser(QUIET=True).get_structure(name, folder / "unrelaxed.pdb")[0]["A"]
    sequence = seq1("".join(residue.resname for residue in chain.get_residues()))
    require(
        len(sequence) == length
        and sha256(sequence.encode()).hexdigest()
        == task["sequence_sha256"]
        == entry["sequence_sha256"],
        f"{name}: predicted mature chain differs",
    )
    ca = alpha_carbon(chain)
    plddt_and_error = read_json(folder / "confidence.json")
    plddt = np.array(plddt_and_error["plddt"])
    pae = np.array(plddt_and_error["pae"])
    observed = [ca[i].bfactor for i in range(1, length + 1)]
    require(
        plddt.shape == (length,)
        and pae.shape == (length, length)
        and (np.isfinite(plddt) & (plddt >= 0) & (plddt <= 100)).all()
        and (np.isfinite(pae) & (pae >= 0)).all()
        and np.max(np.abs(plddt - observed)) < 0.011,
        f"{name}: invalid confidence arrays or C-alpha coverage",
    )
    support = np.array(task["homolog_support_per_query_residue"])
    pfam = np.array(seed_only["homolog_support_per_query_residue"]) > 0
    terminal_added = (support > 0) & ~pfam
    core = pfam & (plddt >= FLOOR)
    site = task["published_site_1based"] - 1
    window = np.abs(np.arange(length) - site) <= 5
    report = {
        "construct_id": task["construct_id"],
        "sequence_sha256": task["sequence_sha256"],
        "formal_rank": task["formal_rank"],
        "input_rows": task["rows"],
        "ptm": entry["ptm"],
        "inference_seconds": entry["inference_seconds"],
        "peak_rss_bytes": entry["peak_rss_bytes"],
        "full_chain": region_metrics(plddt, support, np.ones(length, dtype=bool)),
        "pfam_seed_supported": region_metrics(plddt, support, pfam),
        "mature_augmentation_only": region_metrics(plddt, support, terminal_added),
        "published_site": {
            "position_1based": site + 1,
            "plddt": float(plddt[site]),
            "pfam_seed_homologs": seed_only["homolog_rows_at_published_site"],
            "augmented_mature_homologs": int(support[site]),
            "symmetric_median_pae_to_confident_pfam_core_angstrom": (
                float(np.median((pae[site, core] + pae[core, site]) / 2)) if core.any() else None
            ),
            "plus_minus_five": region_metrics(plddt, support, window),
        },
        "homolog_structure_qc": {
            id_: score_reference(ca, coords, mappings[id_], sequence, core)
            for id_, coords in references.items()
        },
        "geometry_scope": ("confidence_filtered_core" if core.any() else "no_confident_pfam_core"),
    }
    report["common_ca_count"] = report["homolog_structure_qc"]["1MPT"]["comparable_same_residue_ca"]
    return report


def main(root):
    run = root / "mature-augmented"
    input_path = run / "input_manifest.json"
    result_path = run / "pilot_results.json"
    manifest, results = read_json(input_path), read_json(result_path)
    seed_only = read_json(root / "pfam-only" / "input_manifest.json")
    crosswalk_path = root / "public_mature_homolog_crosswalk.json"
    crosswalk = read_json(crosswalk_path)
    require(
        results["msa_input_manifest_sha256"] == digest(input_path)
        and manifest["mature_homolog_crosswalk_sha256"] == digest(crosswalk_path)
        and results["snapshot_manifest_sha256"]
        == manifest["frozen_snapshot_manifest_sha256"]
        == seed_only["frozen_snapshot_manifest_sha256"]
        and results["completed"] == results["attempted"] == len(manifest["tasks"])
        and {task["task"] for task in results["tasks"]} == set(manifest["tasks"]),
        "S8 inference provenance or target membership differs",
    )
    references = load_references(root, crosswalk)
    report = {}
    for entry in results["tasks"]:
        name = entry["task"]
        report[name] = check_task(
            run / name,
            entry,
            manifest["tasks"][name],
            seed_only["tasks"][name],
            references,
            crosswalk["coordinate_maps_1based"][name.split("_")[0]],
        )
    output = {
        "views_manifest_sha256": digest(root.parents[1] / "views/views_manifest.json"),
        "input_manifest_sha256": digest(input_path),
        "pilot_results_sha256": digest(result_path),
        "pfam_only_manifest_sha256": digest(root / "pfam-only" / "input_manifest.json"),
        "mature_homolog_crosswalk_sha256": digest(crosswalk_path),
        "local_geometry_confidence_floor_plddt": FLOOR,
        "scope": "One-recycle structure feasibility; homolog agreement measures only "
        "same-residue confident Pfam-supported geometry.",
        "common_ca_count": min(row["common_ca_count"] for row in report.values()),
        "common_ca_count_scope": "Smallest per-task same-residue 1MPT core count; "
        "ALP I and Sendai keep their respective verified coordinate mappings.",
        "tasks": report,
    }
    (run / "core_quality.json").write_text(
        json.dumps(output, indent=2, allow_nan=False) + "\n",
        encoding="utf-8",
    )
    for name, row in report.items():
        print(name, row["inference_seconds"], row["full_chain"], row["published_site"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("family_directory", type=Path)
    main(parser.parse_args().family_directory)
