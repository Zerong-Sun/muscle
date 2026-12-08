"""Prepare a construct-level structure pilot and audit pre-exposure structure support."""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
from collections import Counter, defaultdict, deque
from pathlib import Path

from verify_dataset import verify

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "outputs/alkaliprotein"
REVIEWED = DATA / "report-v0.6.2/structures"
REFERENCE_LINKS = {"independent_crystal_reference", "same_study_crystal_reference"}
MATCHED_CONTEXT = ("parent_id", "study_id", "exposure_id", "readout_id", "task_id")
SUPPLEMENTAL_PDB = ("1GCO", "1UD2", "2ST1", "4IXL")
GEOMETRY_GROUPS = {
    "asn": "N",
    "gln": "Q",
    "asp": "D",
    "cys": "C",
    "positive": "KRH",
    "negative": "DE",
    "hydrophobic": "AVILMFWY",
}


def read_csv(path):
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle))


def write_csv(path, rows):
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def protein_chains(chains):
    return [
        {
            "chain_id": row["chain_id"],
            "sequence_sha256": row["sequence_sha256"],
            "length": len(row["sequence"]),
            "role": row["chain_role"],
            "copy_number": int(row["copy_number"]) if row["copy_number"] else None,
        }
        for row in sorted(chains, key=lambda row: row["chain_id"])
    ]


def supplemental_references(directory):
    from Bio.PDB.MMCIF2Dict import MMCIF2Dict

    references = defaultdict(list)
    for pdb_id in SUPPLEMENTAL_PDB:
        path = directory / f"{pdb_id}.cif"
        document = MMCIF2Dict(str(path))
        if document["_entry.id"] != [pdb_id]:
            raise ValueError(f"Unexpected entry ID for {path}")
        if pdb_id == "2ST1" and "MSO" in document["_atom_site.label_comp_id"]:
            raise ValueError("2ST1 contains modeled methionine sulfoxide")
        entities = dict(
            zip(
                document["_entity_poly.entity_id"],
                (
                    "".join(seq.split())
                    for seq in document["_entity_poly.pdbx_seq_one_letter_code_can"]
                ),
                strict=True,
            )
        )
        for asym, entity in zip(
            document["_struct_asym.id"], document["_struct_asym.entity_id"], strict=True
        ):
            if entity in entities:
                references[entities[entity]].append((pdb_id, asym, path))
    return references


def geometry_features(path, asym, sequence, *, residue_mask=None, pair_mask=None, label_offset=0):
    import numpy as np
    from Bio.Data.PDBData import protein_letters_3to1_extended, residue_sasa_scales
    from Bio.PDB import MMCIFParser
    from Bio.PDB.SASA import ShrakeRupley

    model = MMCIFParser(QUIET=True, auth_chains=False, auth_residues=False).get_structure(
        path.stem, path
    )[0]
    valid_positions = (
        np.ones(len(sequence), dtype=bool)
        if residue_mask is None
        else np.asarray(residue_mask, dtype=bool)
    )
    if valid_positions.shape != (len(sequence),):
        raise ValueError("Residue mask must span the full assayed sequence")
    if pair_mask is not None and pair_mask.shape != (len(sequence), len(sequence)):
        raise ValueError("Pair mask must span the full assayed sequence")
    chain = model[asym].copy()
    for residue in list(chain):
        index = residue.id[1] - label_offset
        if (
            not 1 <= index <= len(sequence)
            or protein_letters_3to1_extended.get(residue.resname) != sequence[index - 1]
            or not valid_positions[index - 1]
        ):
            chain.detach_child(residue.id)
    matched = list(chain)
    if not matched:
        raise ValueError(f"No correctly mapped residues for {path.stem}/{asym}")
    ShrakeRupley(n_points=100).compute(chain, level="R")
    ca = [r for r in matched if "CA" in r and (r["CA"].occupancy or 0) > 0]
    if not ca:
        raise ValueError(f"No C-alpha coordinates for {path.stem}/{asym}")
    positions = np.array([r.id[1] - label_offset for r in ca])
    coords = np.array([r["CA"].coord for r in ca], dtype="float64")
    matrix = np.linalg.norm(coords[:, None] - coords, axis=2)
    nearby = (matrix <= 8) & (abs(positions[:, None] - positions) > 1)
    if pair_mask is not None:
        nearby &= pair_mask[np.ix_(positions - 1, positions - 1)]
    contacts = nearby.sum(axis=1)
    radius = np.sqrt(np.square(coords - coords.mean(axis=0)).sum(axis=1).mean())
    max_sasa = residue_sasa_scales["Sander"]
    rsa = {
        r.id[1] - label_offset: min(float(r.sasa) / max_sasa[r.resname], 1.0)
        for r in matched
        if r.resname in max_sasa
    }
    values = list(rsa.values())
    features = {
        "ca_radius_of_gyration_angstrom": radius,
        "ca_contacts_8a_mean": contacts.mean(),
        "ca_contacts_8a_sd": contacts.std(),
        "ca_contacts_8a_median": np.median(contacts),
        "ca_contacts_8a_q90": np.quantile(contacts, 0.9),
        "rsa_mean": np.mean(values),
        "rsa_sd": np.std(values),
        "rsa_median": np.median(values),
        "rsa_exposed_fraction_ge_025": np.mean(np.array(values) >= 0.25),
    }
    for name, letters in GEOMETRY_GROUPS.items():
        group_rsa = [value for idx, value in rsa.items() if sequence[idx - 1] in letters]
        group_contacts = contacts[[sequence[idx - 1] in letters for idx in positions]]
        features[f"{name}_coordinate_residue_count"] = len(group_rsa)
        features[f"{name}_rsa_mean"] = np.mean(group_rsa) if group_rsa else 0.0
        features[f"{name}_ca_contact_mean"] = group_contacts.mean() if group_contacts.size else 0.0
    quality = {
        "coord_coverage": len(matched) / len(sequence),
        "ca_coverage": len(ca) / len(sequence),
    }
    if not all(math.isfinite(value) for value in [*quality.values(), *features.values()]):
        raise ValueError(f"Non-finite geometry for {path.stem}/{asym}")
    return quality, features


def write_cache(output, filename, features, provenance):
    import numpy as np

    ids = sorted(features)
    names = list(features[ids[0]])
    path = output / filename
    np.savez_compressed(
        path,
        construct_id=np.array(ids),
        embeddings=np.array(
            [[features[key][name] for name in names] for key in ids], dtype="float32"
        ),
    )
    path.with_suffix(".npz.json").write_text(
        json.dumps(
            {
                "npz_sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
                "feature_names": names,
                "provenance": provenance,
            },
            indent=2,
        )
        + "\n",
        encoding="utf-8",
    )


def pilot_selection(queue, limit):
    buckets = defaultdict(deque)
    for row in queue:
        if row["state"] == "needs_reference_search_or_prediction":
            key = (row["priority"], row["family_ids"], row["model_route"], row["length_band"])
            buckets[key].append(row)
    picked = []
    for priority in ("P1", "P2"):
        keys = sorted(key for key in buckets if key[0] == priority)
        while keys and len(picked) < limit:
            for key in keys:
                if len(picked) == limit:
                    break
                picked.append(buckets[key].popleft())
            keys = [key for key in keys if buckets[key]]
    return {row["construct_id"]: index for index, row in enumerate(picked, 1)}


def main(snapshot, reviewed, output, limit, supplemental=None):
    tables = verify(snapshot)
    structures = {row["pdb_id"]: row for row in read_csv(reviewed / "structures.csv")}
    for row in structures.values():
        with (reviewed / row["mmcif_path"]).open("rb") as handle:
            if hashlib.file_digest(handle, "sha256").hexdigest() != row["sha256"]:
                raise ValueError(f"Coordinate hash drift for {row['pdb_id']}")

    scope = [
        row
        for row in tables["observations"]
        if row["candidate_status"] == "direct_full_sequence_candidate"
        and row["evidence_role"] == "direct"
        and not row["duplicate_of"]
        and row["label_kind"] in {"point", "interval", "left_censored", "right_censored"}
    ]
    observations = defaultdict(list)
    chains = defaultdict(list)
    references = defaultdict(list)
    excluded_references = defaultdict(set)
    contexts = defaultdict(set)
    for row in scope:
        observations[row["construct_id"]].append(row)
        if row["parent_id"]:
            contexts[tuple(row[key] for key in MATCHED_CONTEXT)].add(row["construct_id"])
    for row in tables["chains"]:
        chains[row["construct_id"]].append(row)
    for row in read_csv(reviewed / "structure_chain_mapping.csv"):
        construct = row["construct_id"]
        if construct not in observations:
            continue
        if row["structure_assay_linkage"] not in REFERENCE_LINKS:
            excluded_references[construct].add(row["pdb_id"])
        elif row["canonical_sequence_match"] == "exact_full_length":
            references[construct].append(row)

    builds = {row["construct_id"]: row for row in tables["constructs"]}
    queue = []
    best_mappings = []
    extra = supplemental_references(supplemental) if supplemental else {}
    quality_cache, geometry_cache = {}, {}
    for construct, records in sorted(observations.items()):
        build = builds[construct]
        rows = chains[construct]
        composition = protein_chains(rows)
        if not composition or any(not chain["length"] for chain in composition):
            raise ValueError(f"Incomplete chain evidence for {construct}")
        for row in rows:
            expected = hashlib.sha256(row["sequence"].encode()).hexdigest()
            if row["sequence_sha256"] != expected:
                raise ValueError(f"Sequence hash drift for {row['chain_id']}")

        monomer_input = len(rows) == 1 and composition[0]["copy_number"] in {None, 1}
        matches = [
            row
            for row in references[construct]
            if monomer_input and row["assayed_chain_sha256"] == rows[0]["sequence_sha256"]
        ]
        matches.sort(
            key=lambda row: (
                row["structure_assay_linkage"] != "independent_crystal_reference",
                -float(row["ca_coverage_fraction"]),
                row["pdb_id"],
                row["label_asym_id"],
            )
        )
        chosen = matches[0] if matches else None
        if supplemental and monomer_input:
            seq = rows[0]["sequence"]
            candidates = [
                (pdb, asym, path, "independent_public_crystal_reference")
                for pdb, asym, path in extra.get(seq, ())
            ]
            for ref in matches:
                pdb = ref["pdb_id"]
                candidates.append(
                    (
                        pdb,
                        ref["label_asym_id"],
                        reviewed / structures[pdb]["mmcif_path"],
                        ref["structure_assay_linkage"],
                    )
                )
            evaluated = []
            for pdb, asym, path, link in candidates:
                quality, geometry = geometry_features(path, asym, seq)
                evaluated.append((pdb, asym, path, link, quality, geometry))
            if evaluated:
                pdb, asym, path, link, quality, geometry = min(
                    evaluated,
                    key=lambda item: (
                        item[3] == "same_study_crystal_reference",
                        -item[4]["ca_coverage"],
                        item[0],
                        item[1],
                    ),
                )
                chosen = {
                    "construct_id": construct,
                    "assayed_chain_sha256": rows[0]["sequence_sha256"],
                    "pdb_id": pdb,
                    "label_asym_id": asym,
                    "structure_assay_linkage": link,
                    "coordinates_sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
                    "source_url": f"https://www.rcsb.org/structure/{pdb}",
                    **quality,
                }
                quality_cache[construct] = quality
                geometry_cache[construct] = geometry
        if chosen:
            best_mappings.append(chosen)
        max_len = max(chain["length"] for chain in composition)
        priority = (
            "P1"
            if any(
                row["domain"] in {"binding", "chemical", "physical"}
                or len(contexts.get(tuple(row[key] for key in MATCHED_CONTEXT), ())) > 1
                for row in records
            )
            else "P2"
        )
        state = "reference_chain_available" if chosen else "needs_reference_search_or_prediction"
        queue.append(
            {
                "construct_id": construct,
                "construct_name": build["construct_name"],
                "sequence_status": build["sequence_status"],
                "chain_composition_json": json.dumps(composition, separators=(",", ":")),
                "construct_metadata_json": build["metadata_json"],
                "chain_count": len(rows),
                "max_chain_length": max_len,
                "length_band": "01_le256"
                if max_len <= 256
                else "02_le512"
                if max_len <= 512
                else "03_le1022"
                if max_len <= 1022
                else "04_gt1022",
                "family_ids": "|".join(sorted({row["family_id"] for row in records})),
                "study_ids": "|".join(sorted({row["study_id"] for row in records})),
                "task_ids": "|".join(sorted({row["task_id"] for row in records})),
                "observations": len(records),
                "priority": priority,
                "model_route": "single_chain_geometry"
                if monomer_input
                else "assembly_review_multimer",
                "state": state,
                "reference_pdb_id": chosen["pdb_id"] if chosen else "",
                "reference_scope": "chain_geometry_only" if chosen else "",
                "outcome_linked_pdb_excluded": "|".join(sorted(excluded_references[construct])),
                "pilot_rank": "",
            }
        )

    ranks = pilot_selection(queue, limit)
    for row in queue:
        row["pilot_rank"] = ranks.get(row["construct_id"], "")
    target_support = defaultdict(lambda: {"constructs": set(), "studies": set(), "observations": 0})
    for row in best_mappings:
        for obs in observations[row["construct_id"]]:
            coverage = target_support[obs["task_id"]]
            coverage["constructs"].add(obs["construct_id"])
            coverage["studies"].add(obs["study_id"])
            coverage["observations"] += 1
    output.mkdir(parents=True, exist_ok=True)
    write_csv(output / "structure_queue.csv", queue)
    pilot_chains = {}
    pilot_jobs = []
    for row in sorted((row for row in queue if row["pilot_rank"]), key=lambda r: r["pilot_rank"]):
        cid = row["construct_id"]
        chain_hash = ""
        if row["model_route"] == "single_chain_geometry":
            chain = chains[cid][0]
            chain_hash = chain["sequence_sha256"]
            pilot_chains[chain_hash] = chain["sequence"]
        pilot_jobs.append(
            {
                "pilot_rank": row["pilot_rank"],
                "construct_id": cid,
                "input_fasta_id": chain_hash,
                "model_route": row["model_route"],
                "state": "input_prepared_pending_reference_lookup"
                if chain_hash
                else "requires_assembly_and_modification_review",
            }
        )
    if pilot_jobs:
        write_csv(output / "structure_pilot_manifest.csv", pilot_jobs)
    with (output / "pilot_single_chain_inputs.fasta").open("w", encoding="ascii") as handle:
        for digest, sequence in pilot_chains.items():
            handle.write(f">{digest}\n{sequence}\n")
    if best_mappings:
        write_csv(output / "reference_chain_mappings.csv", best_mappings)
    if geometry_cache:
        write_cache(
            output,
            "structure_quality.npz",
            quality_cache,
            "Coverage masks for exact deposited single-chain sequences",
        )
        write_cache(
            output,
            "structure_geometry.npz",
            geometry_cache,
            "Intrachain C-alpha contacts and isolated-chain Shrake-Rupley RSA",
        )
    report = {
        "snapshot": snapshot.name,
        "snapshot_manifest_sha256": hashlib.sha256(
            (snapshot / "manifest.json").read_bytes()
        ).hexdigest(),
        "structure_bundle_manifest_sha256": hashlib.sha256(
            (reviewed / "bundle_manifest.json").read_bytes()
        ).hexdigest(),
        "scope": "verified direct quantitative construct candidates, ranked without outcome values",
        "queue_status_counts": dict(Counter(row["state"] for row in queue)),
        "constructs": len(queue),
        "observations": len(scope),
        "pilot_selected": len(ranks),
        "pilot_single_chain_inputs_prepared": len(pilot_chains),
        "pilot_constructs_pending_assembly_review": sum(
            not job["input_fasta_id"] for job in pilot_jobs
        ),
        "pilot_executed": 0,
        "target_support_from_available_pre_exposure_chain_geometry": {
            key: {
                name: sorted(value) if isinstance(value, set) else value
                for name, value in values.items()
            }
            for key, values in sorted(target_support.items())
        },
        "af2_predictions_run": 0,
        "m7_m8_ready": any(len(group["studies"]) >= 3 for group in target_support.values()),
        "matching_scope": "reviewed PDB entries; exhaustive PDB and AFDB matching remains pending",
        "geometry_cache_constructs": len(geometry_cache),
        "geometry_cache_limitations": "DSSP, inter-chain contacts, PAE and pLDDT are unavailable",
        "input_note": "One reported chain with unknown copy number provides chain geometry only.",
    }
    (output / "structure_readiness.json").write_text(
        json.dumps(report, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )
    print(json.dumps(report, ensure_ascii=False))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--snapshot", type=Path, default=DATA / "local-v0.6.2-sequence-review")
    parser.add_argument("--reviewed", type=Path, default=REVIEWED)
    parser.add_argument(
        "--output", type=Path, default=ROOT / "outputs/alkali-mac-training/structure"
    )
    parser.add_argument("--pilot-count", type=int, default=25)
    parser.add_argument("--supplemental-mmcif", type=Path)
    options = parser.parse_args()
    if options.pilot_count < 1:
        parser.error("--pilot-count must be positive")
    main(
        options.snapshot,
        options.reviewed,
        options.output,
        options.pilot_count,
        options.supplemental_mmcif,
    )
