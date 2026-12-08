"""Audit public structure accessions against local constructs and extend chain caches."""

import argparse
import json
import shutil
from collections import defaultdict
from pathlib import Path

import numpy as np
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from build_dataset import digest
from mac_training_structure import geometry_features, read_csv, write_cache, write_csv
from verify_dataset import require

PDB_SCOPE = {
    "1RWB": ("same_study_crystal_reference", "Separate crystallographic preparation at pH 6.5"),
    "1TRZ": ("reference_only", "Zinc-bound insulin hexamer"),
    "2JV1": ("reference_only", "Insulin A1B1 in acidic aqueous acetonitrile, 50 NMR models"),
    "1OVA": ("independent_crystal_reference", "Native ovalbumin, deposited with an acetyl cap"),
    "1VAC": ("mapped_partial_or_homolog", "Eight-residue ovalbumin peptide"),
    "4A05": ("mapped_partial_or_homolog", "CtCel6A catalytic core, not full expression chain"),
}
AF_MODELS = ("P00782", "P01012", "P01308", "P40288", "Q5G2D4", "Q65MP4", "Q93I48")
MODEL_PDB = {"1RWB", "1OVA"}


def polymer_chains(cif):
    entity_sequences = {
        entity: "".join(sequence.split())
        for entity, sequence in zip(
            cif["_entity_poly.entity_id"],
            cif["_entity_poly.pdbx_seq_one_letter_code_can"],
            strict=True,
        )
    }
    return {
        asym: entity_sequences[entity]
        for asym, entity in zip(cif["_struct_asym.id"], cif["_struct_asym.entity_id"], strict=True)
        if entity in entity_sequences
    }


def assayed_polymer_chains(cif):
    polymers = polymer_chains(cif)
    if cif["_entry.id"] != ["1OVA"]:
        return polymers, 0
    scheme = "_pdbx_poly_seq_scheme."
    first_components = {
        asym: component
        for asym, position, component in zip(
            cif[scheme + "asym_id"], cif[scheme + "seq_id"], cif[scheme + "mon_id"], strict=True
        )
        if position == "1"
    }
    entity_entries = cif["_entity_poly.pdbx_seq_one_letter_code"]
    require(
        all(seq.startswith("(ACE)") for seq in entity_entries)
        and all(
            len(seq) == 386 and seq.startswith("X") and first_components.get(asym) == "ACE"
            for asym, seq in polymers.items()
        ),
        "1OVA acetyl cap and mature residue numbering could not be verified",
    )
    return {asym: sequence[1:] for asym, sequence in polymers.items()}, 1


def reference_rows(public, output, chain_groups):
    rows = []
    confirmed = {}
    for pdb, (classification, reason) in PDB_SCOPE.items():
        path = public / f"{pdb}.cif"
        entry = MMCIF2Dict(str(path))
        require(entry.get("_entry.id") == [pdb], f"{path}: unexpected entry")
        polymers, label_offset = assayed_polymer_chains(entry)
        if pdb in MODEL_PDB | {"1TRZ", "2JV1"}:
            shutil.copyfile(path, output / "mmcif" / path.name)
        resolution = entry.get("_refine.ls_d_res_high", [""])[0]
        assembly = entry.get("_pdbx_struct_assembly.oligomeric_details", [])
        for construct_id, chains in chain_groups.items():
            exact = {
                c["chain_id"]: sorted(
                    asym for asym, seq in polymers.items() if seq == c["sequence"]
                )
                for c in chains
            }
            partial = {
                c["chain_id"]: sorted(
                    asym
                    for asym, seq in polymers.items()
                    if seq != c["sequence"] and (seq in c["sequence"] or c["sequence"] in seq)
                )
                for c in chains
            }
            if not any(exact.values()) and not any(partial.values()):
                continue
            usable = pdb in MODEL_PDB and len(chains) == 1 and all(exact.values())
            if usable:
                require(pdb not in confirmed, f"Multiple undistinguished candidates for {pdb}")
                require(
                    pdb != "1RWB" or entry.get("_exptl_crystal_grow.pH") == ["6.5"],
                    "1RWB near-neutral crystallization could not be confirmed",
                )
                confirmed[pdb] = (
                    construct_id,
                    chains[0],
                    exact[chains[0]["chain_id"]][0],
                    path,
                    label_offset,
                )
            rows.append(
                {
                    "pdb_id": pdb,
                    "construct_id": construct_id,
                    "structure_assay_linkage": classification,
                    "model_chain_geometry": str(usable).lower(),
                    "exact_chain_count": sum(bool(value) for value in exact.values()),
                    "assayed_chain_count": len(chains),
                    "exact_mapping_json": json.dumps(exact, sort_keys=True),
                    "partial_mapping_json": json.dumps(partial, sort_keys=True),
                    "deposited_assembly": "|".join(sorted(set(assembly))),
                    "crystallization_ph": entry.get("_exptl_crystal_grow.pH", [""])[0],
                    "resolution_angstrom": resolution,
                    "label_seq_id_offset": label_offset,
                    "structure_sha256": digest(path),
                    "source_url": f"https://www.rcsb.org/structure/{pdb}",
                    "review_note": reason,
                }
            )
    require(confirmed.keys() == MODEL_PDB, "Expected exact assay chains were not identified")
    return rows, confirmed


def afdb_audit(public, output, groups):
    rows = []
    for accession in AF_MODELS:
        records = json.loads((public / f"{accession}.raw.json").read_text(encoding="utf-8"))
        require(len(records) == 1, f"Unresolved AFDB result for {accession}")
        model = records[0]
        sequence = model["uniprotSequence"]
        exact = []
        related = []
        for construct_id, chains in groups.items():
            for chain in chains:
                target = chain["sequence"]
                if sequence == target:
                    exact.append(construct_id)
                elif sequence in target or target in sequence:
                    related.append(construct_id)
        rows.append(
            {
                "accession": accession,
                "model_id": model["entryId"],
                "model_version": model["latestVersion"],
                "residues": len(sequence),
                "exact_constructs": "|".join(sorted(set(exact))),
                "partial_constructs": "|".join(sorted(set(related))),
                "eligible_new_geometry": "false",
                "source_url": f"https://alphafold.ebi.ac.uk/entry/{accession}",
                "reason": "existing experimental geometry preferred"
                if exact
                else "chain bytes differ",
            }
        )
    predicted = public / "AF-P40288-F1.cif"
    model_cif = MMCIF2Dict(str(predicted))
    confidence_path = public / "AF-P40288-F1-confidence.json"
    pae = public / "AF-P40288-F1-pae.json"
    confidence = json.loads(confidence_path.read_text(encoding="utf-8"))
    values = confidence["confidenceScore"]
    require(
        len(values) == 261 and all(0 <= value <= 100 for value in values),
        "Invalid AFDB residue-confidence coverage",
    )
    exact_model = set(polymer_chains(model_cif).values())
    experimental_reference = next(row for row in rows if row["accession"] == "P40288")
    construct = experimental_reference["exact_constructs"]
    require(
        len(groups[construct]) == 1 and exact_model == {groups[construct][0]["sequence"]},
        "AFDB model bytes differ from exact metadata",
    )
    pae_matrix = np.array(json.loads(pae.read_text(encoding="utf-8"))[0]["predicted_aligned_error"])
    require(
        pae_matrix.shape == (261, 261)
        and np.isfinite(pae_matrix).all()
        and np.all(pae_matrix >= 0),
        "Invalid AFDB PAE matrix",
    )
    for path in (predicted, confidence_path, pae):
        shutil.copyfile(path, output / "mmcif" / path.name)
    return rows, {
        "model": "AF-P40288-F1 v6",
        "exact_construct": construct,
        "mean_plddt": float(np.mean(values)),
        "fraction_plddt_at_least_70": float(np.mean(np.array(values) >= 70)),
        "model_role": "alternate prediction; exact experimental reference preferred",
        "license": "CC-BY-4.0",
        "paths_sha256": {path.name: digest(path) for path in (predicted, confidence_path, pae)},
    }


def add_cache_rows(base, output, name, extra):
    filename = f"structure_{name}.npz"
    path = base / filename
    metadata = json.loads(path.with_suffix(".npz.json").read_text(encoding="utf-8"))
    require(metadata["npz_sha256"] == digest(path), f"{path}: invalid source checksum")
    names = metadata["feature_names"]
    require(
        all(list(values) == names for values in extra.values()), f"{name}: descriptor order differs"
    )
    with np.load(path, allow_pickle=False) as cache:
        require(
            extra.keys().isdisjoint(cache["construct_id"]),
            "Existing structure would be overwritten",
        )
        original = {
            key: dict(zip(names, vector, strict=True))
            for key, vector in zip(cache["construct_id"].tolist(), cache["embeddings"], strict=True)
        }
    write_cache(output, filename, {**original, **extra}, metadata["provenance"])


def run(root, public, output):
    views = root / "views"
    original = root / "structure"
    manifest = json.loads((views / "views_manifest.json").read_text(encoding="utf-8"))
    for name in ("observations.csv", "constructs.csv"):
        require(digest(views / name) == manifest["tables"][name]["sha256"], f"{name}: frozen view")
    observations = [
        row for row in read_csv(views / "observations.csv") if row["model_eligible"] == "true"
    ]
    ids = {row["construct_id"] for row in observations}
    chain_groups = {
        row["construct_id"]: json.loads(row["chains_json"])
        for row in read_csv(views / "constructs.csv")
        if row["construct_id"] in ids
    }
    (output / "mmcif").mkdir(parents=True, exist_ok=True)
    references, confirmation = reference_rows(public, output, chain_groups)
    afdb_rows, prediction = afdb_audit(public, output, chain_groups)
    base_refs = read_csv(original / "reference_chain_mappings.csv")
    added_refs = []
    quality = {}
    geometry = {}
    mapped = {row["construct_id"] for row in base_refs}
    for pdb, (construct, chain, asym, path, label_offset) in confirmation.items():
        require(construct not in mapped, "Duplicate preferred reference")
        quality[construct], geometry[construct] = geometry_features(
            path, asym, chain["sequence"], label_offset=label_offset
        )
        added_refs.append(
            {
                "construct_id": construct,
                "assayed_chain_sha256": chain["sequence_sha256"],
                "pdb_id": pdb,
                "label_asym_id": asym,
                "structure_assay_linkage": PDB_SCOPE[pdb][0],
                "coordinates_sha256": digest(path),
                "source_url": f"https://www.rcsb.org/structure/{pdb}",
                **quality[construct],
                "label_seq_id_offset": label_offset,
            }
        )
        mapped.add(construct)
    write_csv(output / "pdb_search_audit.csv", references)
    write_csv(output / "afdb_search_audit.csv", afdb_rows)
    write_csv(
        output / "reference_chain_mappings.csv",
        sorted(
            [{**row, "label_seq_id_offset": 0} for row in base_refs] + added_refs,
            key=lambda row: row["construct_id"],
        ),
    )
    add_cache_rows(original, output, "quality", quality)
    add_cache_rows(original, output, "geometry", geometry)

    coverage = defaultdict(list)
    for row in observations:
        if row["construct_id"] in mapped:
            coverage[row["task_id"]].append(row)
    report = {
        "snapshot_manifest_sha256": manifest["snapshot_manifest_sha256"],
        "views_manifest_sha256": digest(views / "views_manifest.json"),
        "coordinate_policy": (
            "Public accession lookups, local exact sequence checks. "
            "Opt-in chain geometry from pre-exposure or separate crystallographic preparations."
        ),
        "public_pdb_ids_checked": list(PDB_SCOPE),
        "public_afdb_accessions_checked": list(AF_MODELS),
        "new_single_chain_geometry": next(row for row in added_refs if row["pdb_id"] == "1RWB"),
        "new_single_chain_geometries": added_refs,
        "exact_insulin_reference": "2JV1 A1B1, 1TRZ zinc hexamer; assembly context kept separate",
        "afdb_confidence_reference": prediction,
        "chain_geometry_counts": {
            task: {
                "observations": len(rows),
                "constructs": len({row["construct_id"] for row in rows}),
                "studies": len({row["study_id"] for row in rows}),
            }
            for task, rows in sorted(coverage.items())
        },
        "outcome_linked_exclusions": ["1UHG"],
        "scope": ("Targeted accession audit and experimental single-chain reference geometries."),
    }
    (output / "structure_catalogue.json").write_text(
        json.dumps(report, indent=2) + "\n", encoding="utf-8"
    )
    print(f"{len(base_refs)} + {len(added_refs)} structure geometries")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output_root", type=Path)
    parser.add_argument("download_directory", type=Path)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    run(
        args.output_root,
        args.download_directory,
        args.output or args.output_root / "structure-catalogue",
    )
