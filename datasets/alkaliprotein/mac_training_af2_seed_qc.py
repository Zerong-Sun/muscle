"""Compare matched AlphaFold2 CPU seeds for the exact 4IXL industrial xylanase chain."""

import argparse
import csv
from itertools import combinations
from pathlib import Path

import numpy as np
from Bio.Data.PDBData import protein_letters_3to1_extended
from Bio.PDB import MMCIFParser
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from Bio.SVDSuperimposer import SVDSuperimposer
from build_dataset import digest
from mac_training_af2_pilot import (
    SEED,
    SENSITIVITY_MSA_SHA256,
    SENSITIVITY_SEEDS,
    SENSITIVITY_TARGET,
    TARGETS,
    pilot_inputs,
)
from mac_training_reference_catalogue import polymer_chains
from mac_training_structure_qc import (
    CONTACT_ANGSTROM,
    MAX_PAE_ANGSTROM,
    THRESHOLDS,
    confidence_arrays,
    json_load,
    prediction_coordinates,
    write_report,
)
from verify_dataset import require

MATCHED_SETTINGS = (
    "snapshot_manifest_sha256",
    "weights",
    "platform",
    "versions",
    "model_preset",
    "requested_recycles",
    "msa_depth",
    "templates",
    "relaxation",
    "inference_network_blocked",
    "msa_input_manifest_sha256",
)


def reference_coordinates(path, sequence):
    require(polymer_chains(MMCIF2Dict(str(path)))["A"] == sequence, "4IXL polymer differs")
    chain = MMCIFParser(QUIET=True, auth_chains=False, auth_residues=False).get_structure(
        "4IXL", str(path)
    )[0]["A"]
    coords = np.full((len(sequence), 3), np.nan)
    for residue in chain:
        kind, position, insertion = residue.id
        if kind != " " or "CA" not in residue:
            continue
        require(
            insertion == " "
            and 1 <= position <= len(sequence)
            and protein_letters_3to1_extended[residue.resname] == sequence[position - 1],
            f"Unmapped 4IXL A residue {position}",
        )
        coords[position - 1] = residue["CA"].coord
    return coords


def read_seed(run, seed, baseline, record, experiment, sequence):
    summary_path = run / "pilot_results.json"
    summary = json_load(summary_path)
    require(
        summary["seed"] == seed
        and summary["completed"] == summary["attempted"] == len(summary["tasks"])
        and all(summary[key] == baseline[key] for key in MATCHED_SETTINGS),
        f"Seed {seed}: incompatible or incomplete inference",
    )
    (task,) = [row for row in summary["tasks"] if row["task"] == SENSITIVITY_TARGET]
    folder = run / SENSITIVITY_TARGET
    pdb, confidence = folder / "unrelaxed.pdb", folder / "confidence.json"
    a3m = folder / f"{SENSITIVITY_TARGET}.a3m"
    require(
        task["construct_id"] == TARGETS[SENSITIVITY_TARGET]
        and task["sequence_sha256"] == record["sequence_sha256"]
        and task["independent_reference_4ixl_A"]["coordinate_sha256"] == digest(experiment)
        and task["recycles_completed"] == summary["requested_recycles"]
        and digest(a3m) == record["a3m_sha256"]
        and all(digest(path) == task["artifacts_sha256"][path.name] for path in (pdb, confidence)),
        f"Seed {seed}: mismatched target or artifact lineage",
    )
    coords, b_factors = prediction_coordinates(pdb, "A", sequence)
    plddt, pae = confidence_arrays(confidence, None, len(sequence))
    require(
        pae is not None and np.allclose(plddt, b_factors, atol=0.011, rtol=0),
        f"Seed {seed}: incomplete or inconsistent confidence",
    )
    return {
        "coords": coords,
        "plddt": plddt,
        "pae": pae,
        "ptm": task["ptm"],
        "inference_seconds": task["inference_seconds"],
        "reference_rmsd_reported": task["independent_reference_4ixl_A"][
            "global_kabsch_ca_rmsd_angstrom"
        ],
        "pilot_results_sha256": digest(summary_path),
        **{f"{path.name}_sha256": digest(path) for path in (pdb, confidence)},
    }


def aligned_distances(moving, reference):
    if len(moving) < 3:
        return None
    align = SVDSuperimposer()
    align.set(reference, moving)
    align.run()
    return np.linalg.norm(align.get_transformed() - reference, axis=1)


def rmsd(distances):
    return float(np.sqrt(np.mean(np.square(distances)))) if distances is not None else None


def evaluate_mask(indices, seeds, reference):
    residue_delta = abs(indices[:, None] - indices[None, :])
    offdiag = residue_delta != 0
    contact_pairs = (residue_delta > 1) & np.triu(np.ones_like(offdiag), k=1)
    comparable_reference = np.isfinite(reference[indices]).all()
    by_seed, comparisons = {}, []
    paes, contacts = {}, {}
    for seed, data in seeds.items():
        coord = data["coords"][indices]
        plddt = data["plddt"][indices]
        pae = data["pae"][np.ix_(indices, indices)]
        paes[seed] = pae
        distances = np.linalg.norm(coord[:, None] - coord, axis=-1)
        contacts[seed] = contact_pairs & (distances <= CONTACT_ANGSTROM)
        by_seed[seed] = {
            "mean_plddt": float(plddt.mean()) if len(indices) else None,
            "mean_directed_pae_angstrom": float(pae[offdiag].mean()) if offdiag.any() else None,
            "contacts": int(contacts[seed].sum()),
            "contacts_low_pae_both_directions": int(
                (contacts[seed] & (np.maximum(pae, pae.T) <= MAX_PAE_ANGSTROM)).sum()
            ),
            "ca_rmsd_to_4ixl_angstrom": rmsd(aligned_distances(coord, reference[indices]))
            if comparable_reference
            else None,
        }
    for a, b in combinations(seeds, 2):
        delta_plddt = abs(seeds[a]["plddt"][indices] - seeds[b]["plddt"][indices])
        delta_pae = abs(paes[a][offdiag] - paes[b][offdiag])
        union = int((contacts[a] | contacts[b]).sum())
        comparisons.append(
            {
                "seeds": [a, b],
                "plddt_mae_points": float(delta_plddt.mean()) if len(delta_plddt) else None,
                "plddt_max_absolute_difference_points": float(delta_plddt.max())
                if len(delta_plddt)
                else None,
                "pae_mae_angstrom": float(delta_pae.mean()) if len(delta_pae) else None,
                "pae_p95_absolute_difference_angstrom": float(np.quantile(delta_pae, 0.95))
                if len(delta_pae)
                else None,
                "pairwise_ca_rmsd_angstrom": rmsd(
                    aligned_distances(seeds[a]["coords"][indices], seeds[b]["coords"][indices])
                ),
                "ca_contact_jaccard": float((contacts[a] & contacts[b]).sum() / union)
                if union
                else None,
            }
        )
    return {
        "residues": int(len(indices)),
        "positions_1based": (indices + 1).tolist(),
        "directed_pae_offdiagonal_pairs": int(offdiag.sum()),
        "by_seed": by_seed,
        "between_seeds": comparisons,
    }


def write_residues(path, reference, support, seeds):
    observed = np.isfinite(reference).all(axis=1)
    confidence = np.stack([item["plddt"] for item in seeds.values()])
    distances = np.full((len(seeds), len(reference)), np.nan)
    for i, item in enumerate(seeds.values()):
        distances[i, observed] = aligned_distances(item["coords"][observed], reference[observed])
    records = []
    for index, supported in enumerate(support):
        scores = confidence[:, index]
        records.append(
            {
                "assayed_position": index + 1,
                "public_msa_homologs_with_residue": int(supported),
                "experimental_ca_observed": bool(observed[index]),
                **{
                    f"plddt_seed_{seed}": float(value)
                    for seed, value in zip(seeds, scores, strict=True)
                },
                "plddt_seed_range_points": float(np.ptp(scores)),
                **{
                    f"ca_displacement_from_4ixl_seed_{seed}_angstrom": float(distances[i, index])
                    if observed[index]
                    else ""
                    for i, seed in enumerate(seeds)
                },
            }
        )
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(records[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(records)


def main(root):
    source = root / "af2-public-msa"
    output = root / "af2-seed-sensitivity"
    experiment = root / "structure" / "mmcif" / "4IXL.cif"
    manifest = source / "input_manifest.json"
    require(digest(manifest) == SENSITIVITY_MSA_SHA256, "Seed sensitivity WT MSA changed")
    record = json_load(manifest)["tasks"][SENSITIVITY_TARGET]
    chains, views = pilot_inputs(root / "views", {SENSITIVITY_TARGET: TARGETS[SENSITIVITY_TARGET]})
    chain = chains[SENSITIVITY_TARGET]
    sequence = chain["sequence"]
    require(chain["sequence_sha256"] == record["sequence_sha256"], "A3M maps a different chain")
    baseline = json_load(source / "pilot_results.json")
    require(
        baseline["snapshot_manifest_sha256"] == views["snapshot_manifest_sha256"]
        and baseline["msa_input_manifest_sha256"] == SENSITIVITY_MSA_SHA256,
        "Seed-0 snapshot or MSA source changed",
    )
    runs = {SEED: source, **{seed: output / f"seed-{seed}" for seed in SENSITIVITY_SEEDS}}
    seeds = {
        seed: read_seed(folder, seed, baseline, record, experiment, sequence)
        for seed, folder in runs.items()
    }
    reference = reference_coordinates(experiment, sequence)
    observed = np.isfinite(reference).all(axis=1)
    support = np.asarray(record["homolog_support_per_query_residue"])
    require(support.shape == (len(sequence),) and observed.sum() == 206, "Invalid shared masks")
    min_confidence = np.min([data["plddt"] for data in seeds.values()], axis=0)
    masks = {
        "full_assayed_chain": np.ones(len(sequence), dtype=bool),
        "experimentally_observed_ca": observed,
        "msa_supported_and_experimentally_observed_ca": (support > 0) & observed,
        **{
            f"msa_supported_observed_ca_all_seeds_plddt_ge_{threshold}": (
                (support > 0) & observed & (min_confidence >= threshold)
            )
            for threshold in THRESHOLDS
        },
    }
    comparisons = {
        name: evaluate_mask(np.flatnonzero(mask), seeds, reference) for name, mask in masks.items()
    }
    for seed, data in seeds.items():
        require(
            abs(
                comparisons["experimentally_observed_ca"]["by_seed"][seed][
                    "ca_rmsd_to_4ixl_angstrom"
                ]
                - data["reference_rmsd_reported"]
            )
            < 0.003,
            f"Seed {seed}: 4IXL RMSD does not reproduce from written PDB coordinates",
        )
    residues_path = output / "per_residue_seed_comparison.csv"
    write_residues(residues_path, reference, support, seeds)
    write_report(
        output / "seed_sensitivity_summary.json",
        {
            "target": SENSITIVITY_TARGET,
            "construct_id": TARGETS[SENSITIVITY_TARGET],
            "sequence_sha256": record["sequence_sha256"],
            "experimental_reference": "4IXL chain A",
            "reference_mmcif_sha256": digest(experiment),
            "residue_comparison_csv_sha256": digest(residues_path),
            "common_settings": {key: baseline[key] for key in MATCHED_SETTINGS},
            "seed_artifacts": {
                seed: {
                    key: value for key, value in data.items() if not isinstance(value, np.ndarray)
                }
                for seed, data in seeds.items()
            },
            "mask_and_metric_definitions": {
                "msa_supported": "At least one reviewed homolog covers the position",
                "observed": "Same sequence position with a C-alpha atom in experimental 4IXL A",
                "plddt_masks": "All seeds meet threshold on MSA-supported observed positions",
                "rmsd": "Rigid least-squares C-alpha fit on each common mask",
                "pae": "Both directions included, diagonal excluded, compared between seeds",
                "contacts": "C-alpha within 8 angstrom on non-adjacent assay residues",
                "scope": "One enzyme, one MSA and checkpoint, one recycle, three seeds",
            },
            "common_mask_comparisons": comparisons,
        },
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("training_root", type=Path)
    main(parser.parse_args().training_root)
