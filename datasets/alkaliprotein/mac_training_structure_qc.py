"""Add DSSP features and audit confidence masks for the reviewed structure candidates."""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import subprocess
from collections import Counter
from pathlib import Path

import numpy as np
from Bio.Data.PDBData import protein_letters_3to1_extended
from Bio.PDB import MMCIFParser, PDBParser
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from build_dataset import digest
from mac_training_reference_catalogue import assayed_polymer_chains, polymer_chains
from mac_training_structure import geometry_features, read_csv, write_cache, write_csv
from verify_dataset import require, verify

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "outputs/alkaliprotein"
WORK = ROOT / "outputs/alkali-mac-training"
SOURCE_DIRS = (
    WORK / "structure-catalogue/mmcif",
    WORK / "structure/mmcif",
    DATA / "report-v0.6.2/structures/mmcif",
)
SS_CLASSES = {
    "alpha": {"H"},
    "other_helix": {"G", "I", "P"},
    "beta": {"E", "B"},
    "turn_bend": {"T", "S"},
    "coil": {".", "-", " "},
}
THRESHOLDS = (50, 70, 90)
CONTACT_ANGSTROM = 8.0
MAX_PAE_ANGSTROM = 10.0


def json_load(path):
    return json.loads(path.read_text(encoding="utf-8"))


def write_report(path, values):
    path.write_text(json.dumps(values, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def local_dssp(path, dssp, output):
    env = os.environ.copy()
    bundled_data = dssp.resolve().parents[1] / "share/libcifpp"
    if bundled_data.is_dir():
        env.setdefault("LIBCIFPP_DATA_DIR", str(bundled_data))
    result = subprocess.run(
        [dssp, "--output-format=mmcif", str(path), str(output)],
        check=False,
        capture_output=True,
        text=True,
        timeout=120,
        env=env,
    )
    if result.returncode or not output.is_file():
        raise RuntimeError(f"DSSP failed for {path.name}: {result.stderr.strip()}")
    return MMCIF2Dict(str(output))


def dssp_by_position(document, chain, sequence, *, label_offset=0):
    prefix = "_dssp_struct_summary."
    names = ("label_asym_id", "label_seq_id", "label_comp_id", "secondary_structure")
    values = {}
    for asym, position, aa, state in zip(*(document[prefix + key] for key in names), strict=True):
        if asym != chain:
            continue
        num = int(position) - label_offset
        if num < 1 and aa == "ACE":
            continue
        mapped_aa = protein_letters_3to1_extended.get(aa)
        require(
            1 <= num <= len(sequence) and sequence[num - 1] == mapped_aa,
            f"DSSP does not match assay sequence at {chain}/{num}",
        )
        require(num not in values, f"Repeated DSSP residue at {chain}/{num}")
        values[num] = state
    require(values, f"No DSSP residue records for chain {chain}")
    return values


def secondary_features(states):
    distribution = Counter(states.values())
    if not distribution:
        return {f"dssp_{group}_fraction": None for group in SS_CLASSES}
    recognized = set().union(*SS_CLASSES.values())
    require(distribution.keys() <= recognized, f"Unknown DSSP states: {distribution.keys()}")
    return {
        f"dssp_{group}_fraction": sum(distribution[key] for key in names) / len(states)
        for group, names in SS_CLASSES.items()
    }


def chains_by_hash(snapshot):
    tables = verify(snapshot)
    return {r["sequence_sha256"]: r["sequence"] for r in tables["chains"]}


def verify_sequence(sequence, expected):
    require(
        hashlib.sha256(sequence.encode("ascii")).hexdigest() == expected,
        "Assay chain hash does not match the reviewed sequence",
    )


def coordinate_source(pdb, hash_expected, roots):
    files = [root / f"{pdb}.cif" for root in roots]
    paths = [file for file in files if file.is_file() and digest(file) == hash_expected]
    require(paths, f"No coordinate file matches the reviewed checksum for {pdb}")
    return paths[0]


def experimental(snapshot, mappings, dssp, output, roots):
    sequences = chains_by_hash(snapshot)
    output.mkdir(parents=True, exist_ok=True)
    annotations = output / "dssp"
    annotations.mkdir(exist_ok=True)
    documents = {}
    features = {}
    rows = []
    for row in read_csv(mappings):
        pdb, cid = row["pdb_id"], row["construct_id"]
        asym = row["label_asym_id"]
        path = coordinate_source(pdb, row["coordinates_sha256"], roots)
        seq = sequences[row["assayed_chain_sha256"]]
        verify_sequence(seq, row["assayed_chain_sha256"])
        polymers, label_offset = assayed_polymer_chains(MMCIF2Dict(str(path)))
        require(
            polymers.get(asym) == seq and int(row.get("label_seq_id_offset", 0)) == label_offset,
            f"Exact polymer comparison failed for {pdb}/{asym}",
        )
        dssp_path = annotations / f"{pdb}.cif"
        if pdb not in documents:
            documents[pdb] = local_dssp(path, dssp, dssp_path)
        states = dssp_by_position(documents[pdb], asym, seq, label_offset=label_offset)
        features[cid] = secondary_features(states)
        rows.append(
            {
                "construct_id": cid,
                "pdb_id": pdb,
                "chain": asym,
                "source": "experimental_reference",
                "dssp_residues": len(states),
                "assay_chain_residues": len(seq),
                "dssp_coverage": len(states) / len(seq),
                "assayed_chain_sha256": row["assayed_chain_sha256"],
                "dssp_mmcif_sha256": digest(dssp_path),
                "pdb_mmcif_sha256": digest(path),
            }
        )
    require(len(features) == len(rows) and rows, "Missing or duplicate construct-level DSSP maps")
    write_csv(output / "experimental_dssp_manifest.csv", rows)
    version = subprocess.check_output([dssp, "--version"], text=True, timeout=30).strip()
    write_cache(
        output,
        "structure_dssp.npz",
        features,
        {
            "tool_version": version,
            "method": "DSSP on reviewed experimental mmCIF bytes",
            "mapping_sha256": digest(mappings),
            "manifest_sha256": digest(output / "experimental_dssp_manifest.csv"),
        },
    )


def confidence_arrays(confidence, pae_file, size):
    raw = json_load(confidence)
    if "confidenceScore" in raw:
        require(raw["residueNumber"] == list(range(1, size + 1)), "Noncontiguous AFDB indices")
        values = np.array(raw["confidenceScore"], dtype=float)
    else:
        values = np.array(raw["plddt"], dtype=float)
    require(
        values.shape == (size,)
        and np.isfinite(values).all()
        and (values >= 0).all()
        and (values <= 100).all(),
        "Invalid pLDDT data",
    )
    pair = json_load(pae_file) if pae_file else raw
    if isinstance(pair, list):
        require(len(pair) == 1, "Only one AFDB PAE matrix may be supplied")
        pair = pair[0]
    array = pair.get("predicted_aligned_error", pair.get("pae"))
    if array is None:
        require(pae_file is None, "The supplied PAE file has no recognized matrix")
        return values, None
    matrix = np.asarray(array, dtype=float)
    require(
        matrix.shape == (size, size) and np.isfinite(matrix).all() and (matrix >= 0).all(),
        "Invalid PAE dimensions or values",
    )
    return values, matrix


def prediction_coordinates(path, chain_id, sequence):
    if path.suffix.lower() in {".cif", ".mmcif"}:
        require(
            polymer_chains(MMCIF2Dict(str(path))).get(chain_id) == sequence,
            "Prediction polymer differs from the exact assay chain",
        )
        parser = MMCIFParser(QUIET=True, auth_chains=False, auth_residues=False)
    else:
        parser = PDBParser(QUIET=True)
    model = parser.get_structure(path.stem, str(path))
    require(len(model) == 1, "A single prediction must contain one coordinate model")
    chain = model[0][chain_id]
    xyz = {}
    b_values = {}
    for residue in chain:
        aa = protein_letters_3to1_extended.get(residue.resname)
        if aa is None:
            continue
        _, position, insertion = residue.id
        require(
            insertion == " "
            and 1 <= position <= len(sequence)
            and sequence[position - 1] == aa
            and position not in xyz,
            f"Invalid predicted residue mapping at {chain_id}/{position}",
        )
        if "CA" in residue:
            xyz[position] = np.asarray(residue["CA"].coord, dtype=float)
            b_values[position] = float(residue["CA"].bfactor)
    require(
        set(xyz) == set(range(1, len(sequence) + 1)),
        "Prediction coordinates do not cover the entire assayed chain",
    )
    coords = np.asarray([xyz[i] for i in range(1, len(sequence) + 1)])
    require(np.isfinite(coords).all(), "Nonfinite predicted coordinates")
    return coords, np.array([b_values[i] for i in range(1, len(sequence) + 1)])


def masked_metrics(states, values, pae, coords):
    n = len(values)
    positions = np.arange(n)
    distances = np.linalg.norm(coords[:, None] - coords, axis=2)
    contacts = np.triu(
        (distances <= CONTACT_ANGSTROM) & (abs(positions[:, None] - positions) > 1), k=1
    )
    reliable_pairs = np.maximum(pae, pae.T) <= MAX_PAE_ANGSTROM if pae is not None else None
    comparisons = []
    for threshold in THRESHOLDS:
        valid = values >= threshold
        trusted_states = {i: state for i, state in states.items() if valid[i - 1]}
        local_pairs = contacts & valid[:, None] & valid[None, :]
        pair_count = int(local_pairs.sum())
        comparisons.append(
            {
                "min_plddt": threshold,
                "trusted_residues": int(valid.sum()),
                "trusted_fraction": float(valid.mean()),
                "dssp_residues_trusted": len(trusted_states),
                "candidate_local_confidence_contact_pairs": pair_count,
                "low_pae_contact_pairs": int((local_pairs & reliable_pairs).sum())
                if reliable_pairs is not None
                else None,
                **secondary_features(trusted_states),
            }
        )
    return comparisons


def predicted(args):
    sequences = chains_by_hash(args.snapshot)
    sequence = sequences[args.sequence_sha256]
    verify_sequence(sequence, args.sequence_sha256)
    plddt, pae = confidence_arrays(args.confidence, args.pae, len(sequence))
    coords, bvalues = prediction_coordinates(args.coordinates, args.chain, sequence)
    require(
        np.allclose(bvalues, plddt, rtol=0, atol=0.11),
        "Predicted coordinate confidence differs from the explicit pLDDT array",
    )
    args.output.mkdir(parents=True, exist_ok=True)
    dssp_path = args.output / "prediction_dssp.cif"
    if args.coordinates.suffix.lower() in {".cif", ".mmcif"}:
        dssp_chain = args.chain
        states = dssp_by_position(
            local_dssp(args.coordinates, args.dssp, dssp_path), dssp_chain, sequence
        )
    else:
        # PDB conversion can rewrite label chain IDs. Read the sole exact polymer back.
        document = local_dssp(args.coordinates, args.dssp, dssp_path)
        matches = [
            chain for chain, polymer in polymer_chains(document).items() if polymer == sequence
        ]
        require(len(matches) == 1, "Converted PDB must have one uniquely mapped exact polymer")
        dssp_chain = matches[0]
        states = dssp_by_position(document, dssp_chain, sequence)
    rows = [
        {
            "sequence_index_1based": i,
            "coordinate_available": "true",
            "source": args.source,
            "plddt": float(value),
            "geometry_eligible_plddt70": str(value >= 70).lower(),
            "dssp_state_at_plddt70": states.get(i, "") if value >= 70 else "",
        }
        for i, value in enumerate(plddt, 1)
    ]
    write_csv(args.output / "prediction_position_masks.csv", rows)
    trusted = plddt >= 70
    geometry = None
    if trusted.any() and pae is not None:
        quality, values = geometry_features(
            dssp_path,
            dssp_chain,
            sequence,
            residue_mask=trusted,
            pair_mask=np.maximum(pae, pae.T) <= MAX_PAE_ANGSTROM,
        )
        geometry = {
            "quality_after_masking": quality,
            "contact_and_masked_chain_sasa_features": {k: float(v) for k, v in values.items()},
        }
    write_report(
        args.output / "confidence_sensitivity.json",
        {
            "source": args.source,
            "chain": args.chain,
            "sequence_sha256": args.sequence_sha256,
            "coordinate_sha256": digest(args.coordinates),
            "confidence_json_sha256": digest(args.confidence),
            "pae_json_sha256": digest(args.pae) if args.pae else None,
            "pae_available": pae is not None,
            "contact_radius_A": CONTACT_ANGSTROM,
            "max_symmetric_pae_A": MAX_PAE_ANGSTROM,
            "ca_positions": len(coords),
            "mean_plddt": float(plddt.mean()),
            "geometry_at_plddt_70": geometry,
            "dssp_mmcif_sha256": digest(dssp_path),
            "sensitivity": masked_metrics(states, plddt, pae, coords),
        },
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="mode", required=True)
    for name in ("experimental", "predicted"):
        p = sub.add_parser(name)
        p.add_argument("--snapshot", type=Path, default=DATA / "local-v0.6.2-sequence-review")
        p.add_argument("--dssp", type=Path, required=True)
        p.add_argument("--output", type=Path, required=True)
    sub.choices["experimental"].add_argument(
        "--mappings", type=Path, default=(WORK / "structure-catalogue/reference_chain_mappings.csv")
    )
    p = sub.choices["predicted"]
    for name in ("coordinates", "confidence"):
        p.add_argument(f"--{name}", type=Path, required=True)
    p.add_argument("--pae", type=Path)
    p.add_argument("--chain", default="A")
    p.add_argument("--sequence-sha256", required=True)
    p.add_argument("--source", required=True, choices=("afdb", "colabfold"))
    args = parser.parse_args()
    if args.mode == "experimental":
        roots = (args.mappings.parent / "mmcif", *SOURCE_DIRS)
        experimental(args.snapshot, args.mappings, args.dssp, args.output, roots)
    else:
        predicted(args)
