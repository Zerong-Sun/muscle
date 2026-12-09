"""Compare published NISTmAb site labels with its two deposited crystal fragments."""

import argparse
import csv
import json
from collections import defaultdict
from hashlib import sha256
from pathlib import Path
from statistics import median

from Bio import SeqIO
from Bio.Data.PDBData import protein_letters_3to1_extended
from Bio.PDB import MMCIFParser
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from Bio.PDB.Model import Model
from Bio.PDB.SASA import ShrakeRupley

PDB_IDS = ("5K8A", "5VGP")
SHORT_DISTANCE = 3.4
SASA_POINTS = 240
RESIDUE_ATOMS = {
    "N": {"N", "CA", "C", "O", "CB", "CG", "OD1", "ND2"},
    "Q": {"N", "CA", "C", "O", "CB", "CG", "CD", "OE1", "NE2"},
}


def read_sites(source, sequences):
    with source.open(encoding="utf-8", newline="") as stream:
        rows = list(csv.DictReader(stream, delimiter="\t"))
    keys = set()
    for row in rows:
        chain, residue = row["chain"], row["source_residue"]
        position = int(row["mature_chain_position"])
        key = (chain, position)
        if key in keys or not 1 <= position <= len(sequences[chain]):
            raise ValueError(f"Repeated or out-of-range site {key}")
        if sequences[chain][position - 1] != residue or residue not in RESIDUE_ATOMS:
            raise ValueError(f"Site {key} fails the mature chain crosswalk")
        if row["source_experimental_class"] not in {"T", "F"}:
            raise ValueError(f"Site {key} has no published T/F class")
        keys.add(key)
    return rows


def exact_chain_matches(document, sequences):
    entities = {}
    for entity, text in zip(
        document["_entity_poly.entity_id"],
        document["_entity_poly.pdbx_seq_one_letter_code_can"],
        strict=True,
    ):
        sequence = "".join(text.split())
        matches = [
            (chain, reference.index(sequence))
            for chain, reference in sequences.items()
            if reference.count(sequence) == 1
        ]
        if len(matches) != 1:
            raise ValueError(f"Entity {entity} has no unique exact mature chain placement")
        chain, offset = matches[0]
        entities[entity] = (chain, offset, sequence)
    return {
        asym: entities[entity]
        for asym, entity in zip(
            document["_struct_asym.id"], document["_struct_asym.entity_id"], strict=True
        )
        if entity in entities
    }


def occupied(residue, atom_name):
    return atom_name in residue and (residue[atom_name].occupancy or 0) > 0


def measure_copies(path, sequences, sites):
    document = MMCIF2Dict(path)
    if document["_entry.id"] != [path.stem]:
        raise ValueError(f"Entry identity differs from {path.name}")
    mappings = exact_chain_matches(document, sequences)
    author_chains = dict(
        zip(document["_atom_site.label_asym_id"], document["_atom_site.auth_asym_id"], strict=True)
    )
    author_residues = {
        (asym, int(label)): auth
        for asym, label, auth in zip(
            document["_atom_site.label_asym_id"],
            document["_atom_site.label_seq_id"],
            document["_atom_site.auth_seq_id"],
            strict=True,
        )
        if asym in mappings and label not in {"?", "."}
    }
    model = MMCIFParser(QUIET=True, auth_chains=False, auth_residues=False).get_structure(
        path.stem, path
    )[0]
    measurements = []
    for assembly_id, operators, chains in zip(
        document["_pdbx_struct_assembly_gen.assembly_id"],
        document["_pdbx_struct_assembly_gen.oper_expression"],
        document["_pdbx_struct_assembly_gen.asym_id_list"],
        strict=True,
    ):
        if operators != "1":
            raise ValueError(f"Expected two deposited polymer chains for {path.stem}/{assembly_id}")
        assembly = Model(int(assembly_id))
        for asym in chains.split(","):
            if asym not in mappings:
                continue
            copy = model[asym].copy()
            _, _, sequence = mappings[asym]
            for residue in copy:
                label = residue.id[1]
                if (
                    not 1 <= label <= len(sequence)
                    or protein_letters_3to1_extended.get(residue.resname) != sequence[label - 1]
                ):
                    raise ValueError(f"Unexpected residue at {path.stem}/{asym}/{label}")
            assembly.add(copy)
        if len(assembly) != 2:
            raise ValueError(f"Expected two deposited polymer chains for {path.stem}/{assembly_id}")
        ShrakeRupley(probe_radius=1.4, n_points=SASA_POINTS).compute(assembly, level="R")
        for chain in assembly:
            role, offset, sequence = mappings[chain.id]
            for row in sites:
                if row["chain"] != role:
                    continue
                mature = int(row["mature_chain_position"])
                label = mature - offset
                if not 1 <= label <= len(sequence):
                    continue
                residue = chain.child_dict.get((" ", label, " "))
                following = chain.child_dict.get((" ", label + 1, " "))
                distance = None
                if (
                    row["source_residue"] == "N"
                    and residue is not None
                    and following is not None
                    and occupied(residue, "CG")
                    and occupied(residue, "C")
                    and occupied(following, "N")
                    and residue["C"] - following["N"] <= 1.8
                ):
                    distance = float(residue["CG"] - following["N"])
                sasa = None
                if residue is not None and all(
                    occupied(residue, name) for name in RESIDUE_ATOMS[row["source_residue"]]
                ):
                    sasa = float(residue.sasa)
                measurements.append(
                    {
                        "chain": role,
                        "mature_chain_position": mature,
                        "pdb_id": path.stem,
                        "assembly_id": assembly_id,
                        "pdb_author_chain": author_chains[chain.id],
                        "pdb_author_residue": author_residues.get((chain.id, label)),
                        "pdb_label_chain": chain.id,
                        "pdb_label_position": label,
                        "sasa_a2": sasa,
                        "cg_next_n_distance_a": distance,
                    }
                )
    return measurements


def summarize(sites, measurements):
    by_site = defaultdict(list)
    for row in measurements:
        by_site[(row["chain"], row["mature_chain_position"])].append(row)
    result = []
    for row in sites:
        key = (row["chain"], int(row["mature_chain_position"]))
        copies = by_site[key]
        distances = [
            copy["cg_next_n_distance_a"]
            for copy in copies
            if copy["cg_next_n_distance_a"] is not None
        ]
        areas = [copy["sasa_a2"] for copy in copies if copy["sasa_a2"] is not None]
        result.append(
            {
                **row,
                "pdb_ids": ",".join(sorted({copy["pdb_id"] for copy in copies})),
                "structure_copies": len(copies),
                "sasa_copies": len(areas),
                "sasa_min_a2": min(areas, default=None),
                "sasa_median_a2": median(areas) if areas else None,
                "sasa_max_a2": max(areas, default=None),
                "distance_copies": len(distances),
                "cg_next_n_min_a": min(distances, default=None),
                "cg_next_n_max_a": max(distances, default=None),
                "distance_below_3_4a_copies": sum(value < SHORT_DISTANCE for value in distances),
            }
        )
    return result


def comparison(rows):
    asn = [row for row in rows if row["source_residue"] == "N" and row["distance_copies"]]
    by_surface = sorted(
        (row for row in asn if row["sasa_median_a2"] is not None),
        key=lambda row: row["sasa_median_a2"],
        reverse=True,
    )
    rules = {
        "existing_ng": [row["existing_ng_hint"] == "True" for row in asn],
        "published_ng_ns_nn": [row["published_ng_ns_nn_rule"] == "True" for row in asn],
        "cg_next_n_under_3_4a_in_any_copy": [row["distance_below_3_4a_copies"] > 0 for row in asn],
        "cg_next_n_under_3_4a_in_all_observed_copies": [
            row["distance_below_3_4a_copies"] == row["distance_copies"] for row in asn
        ],
    }
    return {
        "Asn_T_with_distance": sum(row["source_experimental_class"] == "T" for row in asn),
        "Asn_F_with_distance": sum(row["source_experimental_class"] == "F" for row in asn),
        "Asn_ranked_by_median_sasa": [
            {
                "site": f"{row['chain']}:{row['mature_chain_position']}",
                "source_experimental_class": row["source_experimental_class"],
                "sasa_median_a2": row["sasa_median_a2"],
            }
            for row in by_surface
        ],
        "marked_by_rule": {
            name: {
                label: sum(
                    hit and row["source_experimental_class"] == label
                    for row, hit in zip(asn, flags, strict=True)
                )
                for label in ("T", "F")
            }
            for name, flags in rules.items()
        },
    }


def write_rows(path, rows):
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(
            stream, delimiter="\t", lineterminator="\n", fieldnames=list(rows[0])
        )
        writer.writeheader()
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("site_evidence_directory", type=Path)
    parser.add_argument("structure_directory", type=Path)
    args = parser.parse_args()
    sequence_path = args.site_evidence_directory / "nist_rm8671.fasta"
    site_path = args.site_evidence_directory / "source_site_classes.tsv"
    sequences = {
        record.id.split("|")[1][0]: str(record.seq)
        for record in SeqIO.parse(sequence_path, "fasta")
    }
    if {chain: len(sequence) for chain, sequence in sequences.items()} != {"H": 450, "L": 213}:
        raise ValueError("Expected the NIST RM 8671 mature chain references")
    sites = read_sites(site_path, sequences)
    structures = [args.structure_directory / f"{pdb_id}.cif" for pdb_id in PDB_IDS]
    measurements = [row for path in structures for row in measure_copies(path, sequences, sites)]
    summary = summarize(sites, measurements)
    directory = args.structure_directory
    write_rows(directory / "site_structure.tsv", summary)
    write_rows(directory / "crystal_copies.tsv", measurements)
    report = {
        "site_labels": len(summary),
        "sites_with_complete_residue_sasa": sum(row["sasa_copies"] > 0 for row in summary),
        "sasa_method": (
            "Shrake–Rupley on protein-only deposited biological assemblies, "
            f"probe 1.4 Å, {SASA_POINTS} sphere points"
        ),
        "distance_threshold_a": SHORT_DISTANCE,
        "comparison": comparison(summary),
        "inputs_sha256": {
            path.name: sha256(path.read_bytes()).hexdigest()
            for path in (sequence_path, site_path, *structures)
        },
    }
    (directory / "audit.json").write_text(
        json.dumps(report, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
    )


if __name__ == "__main__":
    main()
