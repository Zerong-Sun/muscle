"""Link reviewed experimental PDB coordinates to a frozen observation snapshot."""

from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
import math
from collections import defaultdict
from pathlib import Path
from tempfile import TemporaryDirectory

import gemmi

PDB_POLICY = "https://www.wwpdb.org/about/usage-policies"
PDB_LICENSE = "https://creativecommons.org/publicdomain/zero/1.0/"
ROOT = Path(__file__).resolve().parents[2]
RELEASE = ROOT / "outputs/alkaliprotein/release-v0.5.0"
OUTPUT = ROOT / "outputs/alkaliprotein/report-structures"

OVALBUMIN = "10.1074/jbc.M305926200"
MONELLIN = "10.1093/protein/2.8.571"
XYN_R = "10.1038/s41598-024-57819-z"
XYN_R_WT_ASSAY = "xynr_ph11_24h_37c_no_added_calcium:WT"

# Linkage records describe the evidence connecting the structure and the assay.
# Exact polymer sequence identity is computed separately for every link.
ANCHORS = {
    "1MOL": (
        "6f55936785a41be83f86653bdbe28cd3e1a99b135caf3d0e90a71dec76aea41c",
        (
            (MONELLIN, "sp1_ph10_cd_spectrum_shape", "independent_crystal_reference"),
            (MONELLIN, "sp1_ph10_thermal_melting_midpoint", "independent_crystal_reference"),
        ),
    ),
    "1UHG": (
        "34113f3027b5711612ad000a0eaa7af4955d7f7b4737e07fecd6b7032ff2f5f0",
        (
            (OVALBUMIN, "a1-ova-crystal-serine-epimerization", "observation_structure"),
            (OVALBUMIN, "a1-ova-dsc-tm", "same_stressed_parent_preparation"),
        ),
    ),
    "7CPK": (
        "7be2e70d97f13a3aeca0fc5a9cb1bccec5884b06076a308266b25c4861c898fd",
        ((XYN_R, XYN_R_WT_ASSAY, "independent_crystal_reference"),),
    ),
    "8XY0": (
        "4b2e6702acbd41050c06623333e0020d3bebe37a82ded460433bed98c9e43f9a",
        ((XYN_R, "xynr_ph11_24h_37c_no_added_calcium:T315Q", "same_study_crystal_reference"),),
    ),
    "8Y1M": (
        "0f08c1b6f8739d447e3bd99a700ebc022cbc13a445638541e8ab471d7266ffc1",
        ((XYN_R, XYN_R_WT_ASSAY, "same_study_crystal_reference"),),
    ),
}


def file_record(data: bytes) -> dict:
    return {"sha256": hashlib.sha256(data).hexdigest(), "size_bytes": len(data)}


def load_snapshot(directory: Path) -> tuple[dict, dict[str, list[dict[str, str]]]]:
    raw_manifest = (directory / "manifest.json").read_bytes()
    declared_tables = json.loads(raw_manifest)["tables"]
    files = {"manifest.json": file_record(raw_manifest)}
    tables = {}
    for name in ("observations", "chains"):
        filename = f"{name}.csv"
        raw = (directory / filename).read_bytes()
        files[filename] = file_record(raw)
        if files[filename]["sha256"] != declared_tables[name]["sha256"]:
            raise ValueError(f"{filename}: SHA-256 differs from the release manifest")
        with io.StringIO(raw.decode("utf-8"), newline="") as handle:
            tables[name] = list(csv.DictReader(handle))
        if len(tables[name]) != declared_tables[name]["rows"]:
            raise ValueError(f"{filename}: row count differs from the release manifest")
    return {"directory_name": directory.name, "files": files}, tables


def write_rows(path: Path, rows: list[dict]) -> None:
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def ranges(values: set[int]) -> str:
    groups: list[list[int]] = []
    for value in sorted(values):
        if groups and groups[-1][-1] + 1 == value:
            groups[-1].append(value)
        else:
            groups.append([value])
    return ",".join(str(part[0]) if len(part) == 1 else f"{part[0]}-{part[-1]}" for part in groups)


def has_coordinates(x: str, y: str, z: str, occupancy: str) -> bool:
    return (
        all(v not in {".", "?"} and math.isfinite(float(v)) for v in (x, y, z, occupancy))
        and float(occupancy) > 0
    )


def map_pdb_chains(block: gemmi.cif.Block, chain_sequence: str) -> list[dict]:
    sequences = {
        entity: "".join(gemmi.cif.as_string(sequence).split())
        for entity, sequence in block.find(
            "_entity_poly.", ["entity_id", "pdbx_seq_one_letter_code_can"]
        )
    }
    asym_entities = {
        asym: entity
        for asym, entity in block.find("_struct_asym.", ["id", "entity_id"])
        if sequences.get(entity) == chain_sequence
    }
    if not asym_entities:
        raise ValueError(f"{block.name}: no deposited polymer exactly matches the assayed sequence")

    positions = set(range(1, len(chain_sequence) + 1))
    atoms: dict[str, set[int]] = defaultdict(set)
    ca_atoms: dict[str, set[int]] = defaultdict(set)
    author_ids: dict[str, set[str]] = defaultdict(set)
    fields = [
        "label_asym_id",
        "auth_asym_id",
        "label_seq_id",
        "label_atom_id",
        "Cartn_x",
        "Cartn_y",
        "Cartn_z",
        "occupancy",
        "pdbx_PDB_model_num",
    ]
    for asym, auth, index, atom, x, y, z, occupancy, model in block.find("_atom_site.", fields):
        if asym not in asym_entities or model != "1" or not has_coordinates(x, y, z, occupancy):
            continue
        position = int(index)
        if position not in positions:
            raise ValueError(f"{block.name}/{asym}: invalid polymer label_seq_id {position}")
        author_ids[asym].add(auth)
        atoms[asym].add(position)
        if atom == "CA":
            ca_atoms[asym].add(position)

    modifications: dict[str, list[dict]] = defaultdict(list)
    mod_fields = ["label_asym_id", "label_seq_id", "label_comp_id", "parent_comp_id", "details"]
    for asym, index, observed, parent, details in block.find(
        "_pdbx_struct_mod_residue.", mod_fields
    ):
        position = int(index)
        if position in atoms[asym]:
            modifications[asym].append(
                {
                    "label_seq_id": position,
                    "component": observed,
                    "parent": parent,
                    "details": gemmi.cif.as_string(details),
                }
            )

    rows = []
    for asym, entity in sorted(asym_entities.items()):
        if len(author_ids[asym]) != 1:
            raise ValueError(f"{block.name}/{asym}: expected one author chain ID with coordinates")
        rows.append(
            {
                "entity_id": entity,
                "label_asym_id": asym,
                "auth_asym_id": next(iter(author_ids[asym])),
                "model_number": 1,
                "canonical_sequence_match": "exact_full_length",
                "assay_indexing": "one_based_equal_to_label_seq_id",
                "sequence_length": len(chain_sequence),
                "position_count_with_coordinates": len(atoms[asym]),
                "coordinate_coverage_fraction": f"{len(atoms[asym]) / len(chain_sequence):.6f}",
                "position_count_with_ca": len(ca_atoms[asym]),
                "ca_coverage_fraction": f"{len(ca_atoms[asym]) / len(chain_sequence):.6f}",
                "position_ranges_with_coordinates": ranges(atoms[asym]),
                "position_ranges_without_coordinates": ranges(positions - atoms[asym]),
                "position_ranges_without_ca": ranges(positions - ca_atoms[asym]),
                "modeled_residue_annotations_json": json.dumps(
                    sorted(modifications[asym], key=lambda row: row["label_seq_id"]),
                    separators=(",", ":"),
                ),
            }
        )
    return rows


def build(release_dir: Path, cif_dir: Path, output_dir: Path) -> None:
    if output_dir.resolve().is_relative_to(release_dir.resolve()):
        raise ValueError("Bundle output must be outside the release snapshot directory")
    snapshot, tables = load_snapshot(release_dir)
    observations = tables["observations"]
    chains_by_construct = defaultdict(list)
    for chain in tables["chains"]:
        chains_by_construct[chain["construct_id"]].append(chain)

    structures = []
    mappings = []
    raw_files = {}
    for pdb_id, (expected_hash, links) in ANCHORS.items():
        path = cif_dir / f"{pdb_id}.cif"
        raw = path.read_bytes()
        actual_hash = hashlib.sha256(raw).hexdigest()
        if actual_hash != expected_hash:
            raise ValueError(f"{path}: SHA-256 differs from the reviewed deposition snapshot")
        block = gemmi.cif.read_string(raw).sole_block()
        if block.name.upper() != pdb_id:
            raise ValueError(f"{path}: unexpected CIF block {block.name}")
        revision = list(
            block.find(
                "_pdbx_audit_revision_history.",
                ["major_revision", "minor_revision", "revision_date"],
            )
        )[-1]
        citation = next(
            doi
            for name, doi in block.find("_citation.", ["id", "pdbx_database_id_DOI"])
            if name == "primary"
        )
        raw_files[path.name] = raw
        structures.append(
            {
                "pdb_id": pdb_id,
                "pdb_version": f"{revision[0]}.{revision[1]}",
                "revision_date": revision[2],
                "title": " ".join(gemmi.cif.as_string(block.find_value("_struct.title")).split()),
                "experimental_method": gemmi.cif.as_string(block.find_value("_exptl.method")),
                "resolution_angstrom": block.find_value("_refine.ls_d_res_high"),
                "crystal_growth_ph": gemmi.cif.as_string(
                    block.find_value("_exptl_crystal_grow.pH") or "?"
                ),
                "pdb_url": f"https://www.rcsb.org/structure/{pdb_id}",
                "structure_doi_url": f"https://doi.org/10.2210/pdb{pdb_id}/pdb",
                "structure_study_url": f"https://doi.org/{citation}",
                "mmcif_url": f"https://files.rcsb.org/download/{path.name}",
                "mmcif_path": f"mmcif/{path.name}",
                "sha256": actual_hash,
                "size_bytes": len(raw),
                "data_license": "CC0-1.0",
                "license_url": PDB_LICENSE,
                "archive_policy_url": PDB_POLICY,
            }
        )
        for study_id, local_id, linkage in links:
            matched = [
                r for r in observations if r["source_id"] == study_id and r["local_id"] == local_id
            ]
            if len(matched) != 1:
                raise ValueError(
                    f"Expected one observation for {study_id} {local_id}, found {len(matched)}"
                )
            observation = matched[0]
            construct_id = observation["construct_id"]
            (chain,) = chains_by_construct[construct_id]
            if hashlib.sha256(chain["sequence"].encode()).hexdigest() != chain["sequence_sha256"]:
                raise ValueError(f"Unexpected release sequence hash for {chain['chain_id']}")
            for coordinates in map_pdb_chains(block, chain["sequence"]):
                mappings.append(
                    {
                        "observation_id": observation["observation_id"],
                        "construct_id": construct_id,
                        "assayed_chain_id": chain["chain_id"],
                        "assayed_chain_sha256": chain["sequence_sha256"],
                        "study_id": observation["study_id"],
                        "task_id": observation["task_id"],
                        "assay_source_url": observation["source_url"],
                        "pdb_id": pdb_id,
                        "structure_assay_linkage": linkage,
                        **coordinates,
                    }
                )

    (output_dir / "mmcif").mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix=".structure-build-", dir=output_dir) as temporary:
        staging = Path(temporary)
        (staging / "mmcif").mkdir()
        for name, raw in raw_files.items():
            (staging / "mmcif" / name).write_bytes(raw)
        write_rows(staging / "structures.csv", structures)
        write_rows(staging / "structure_chain_mapping.csv", mappings)

        payload = {p.relative_to(staging): p for p in staging.rglob("*") if p.is_file()}
        manifest = {
            "bundle_schema_version": "1.0.0",
            "source_snapshot": snapshot,
            "counts": {
                "pdb_structures": len(structures),
                "assayed_chains": len({r["assayed_chain_id"] for r in mappings}),
                "observations": len({r["observation_id"] for r in mappings}),
                "observation_chain_links": len(mappings),
            },
            "files": {p.as_posix(): file_record(payload[p].read_bytes()) for p in sorted(payload)},
        }
        manifest_path = staging / "bundle_manifest.json"
        manifest_path.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
        for relative, source in sorted(payload.items()):
            source.replace(output_dir / relative)
        manifest_path.replace(output_dir / manifest_path.name)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--release-dir", type=Path, default=RELEASE)
    parser.add_argument("--output-dir", type=Path, default=OUTPUT)
    parser.add_argument(
        "--cif-dir", type=Path, help="Directory of pinned raw CIFs, default OUTPUT/mmcif"
    )
    args = parser.parse_args()
    build(args.release_dir, args.cif_dir or args.output_dir / "mmcif", args.output_dir)


if __name__ == "__main__":
    main()
