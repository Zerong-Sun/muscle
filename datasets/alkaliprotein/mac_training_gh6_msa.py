"""Build profile-seed inputs and an independent catalytic-core crosswalk for CtCel6A."""

import argparse
import csv
import json
from hashlib import sha256
from pathlib import Path

from Bio import SeqIO
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from build_report_views import digest
from mac_training_af2_public_msa import ALPHABET, identity_neff
from mac_training_baselines import read_table
from mac_training_gh10_msa import project
from pyhmmer import easel, plan7
from verify_dataset import require

DOI = "10.1007/s13205-022-03339-4"
PAPER = "https://link.springer.com/article/" + DOI
PROFILE = "PF01341.25"
SEED_URL = "https://www.ebi.ac.uk/interpro/api/entry/pfam/PF01341/?annotation=alignment:seed"
EXPERIMENTAL_CORE = "https://www.rcsb.org/structure/4A05"
COMPARE = ("CtCel6A_FL_L173E_Y200F", "CtCel6A_FL")
DEPOSITS = {
    "CtCel6A_FL_L173E_Y200F": ("ct-016b0c4d5855cdbd4b338185", 4, "UZJ23264.1"),
    "CtCel6A_FL_Y200F": ("ct-68d71676543e35cd5b42045c", 12, "UZJ23263.1"),
    "CtCel6A_FL": ("ct-b8953d002015d88fdf7fad4e", 17, "UZJ23261.1"),
    "CtCel6A_FL_L173E": ("ct-c0903b95a7918ee5aebda1a8", 21, "UZJ23262.1"),
}
SEED_MEMBERS = frozenset(
    (
        "G0RB58_TRIR6",
        "G2QA39_THET4",
        "G2QW39_THETT",
        "Q2GMP2_CHAGB",
        "CEL6A_PYRO7",
        "G0S9B2_THET3",
        "CEL6C_PODAN",
        "G4MS86_PYRO7",
        "G2QFW6_THET4",
        "K5XH50_AGABU",
        "A8NEJ3_COPC7",
        "A8NW81_COPC7",
        "G4N2D8_PYRO7",
        "GH6D_PODAN",
        "Q2GTW3_CHAGB",
        "G2Q998_THET4",
        "CEL6B_PODAN",
        "F4H667_CELFA",
        "F4H413_CELFA",
        "D1AC46_THECD",
    )
)
EXPECTED_PDB_LENGTH = 364
CORE_START = 95


def read_json(path):
    return json.loads(path.read_text(encoding="utf-8"))


def write_json(path, value):
    path.write_text(json.dumps(value, indent=2) + "\n", encoding="utf-8")


def read_seed(seed_path, hmm_path):
    pin = next(
        r for r in read_json(seed_path.parent / "manifest.json") if r["pfam_version"] == PROFILE
    )
    require(
        pin["source"] == SEED_URL and pin["sha256"] == digest(seed_path),
        "Public PF01341 seed changed",
    )
    with easel.MSAFile(seed_path, format="stockholm") as handle:
        seed = handle.read()
    with plan7.HMMFile(hmm_path) as handle:
        profile = handle.read()
    require(
        seed.accession == profile.accession == PROFILE
        and len(seed.sequences) == profile.nseq == pin["seed_rows"],
        "GH6 version mismatch",
    )
    homologs = {
        label: "".join(c for c in row.upper() if c in ALPHABET)
        for label, row in zip(seed.names, seed.alignment, strict=True)
        if label.split("/", 1)[0] in SEED_MEMBERS
    }
    require(len(homologs) == len(SEED_MEMBERS), "Reviewed GH6 seed membership changed")
    return profile, len(seed.sequences), homologs


def check_targets(root, references):
    views = root / "views"
    freeze = read_json(views / "views_manifest.json")
    with (root / "structure/structure_pilot_manifest.csv").open(encoding="utf-8", newline="") as f:
        pilot = {row["construct_id"]: row for row in csv.DictReader(f)}
    constructs = {r["construct_id"]: r for r in read_table(views, "constructs.csv", freeze)}
    eligible = {
        row["construct_id"]
        for row in read_table(views, "observations.csv", freeze)
        if row["study_id"] == DOI
        and row["family_id"] == "GH6"
        and row["task_id"] == "enzyme_residual_activity_after_alkali_heat"
        and row["model_eligible"] == "true"
    }
    sequences, tasks = {}, {}
    for name, (cid, rank, accession) in DEPOSITS.items():
        row = constructs[cid]
        model = pilot[cid]
        (chain,) = json.loads(row["chains_json"])
        sequence = chain["sequence"]
        meta = json.loads(row["metadata_json"])
        fasta = references / f"{accession}.fasta"
        public = SeqIO.read(fasta, "fasta")
        expect = sha256(sequence.encode("ascii")).hexdigest()
        require(
            model["pilot_rank"] == str(rank)
            and model["input_fasta_id"] == expect
            and row["sequence_status"] == "verified_reconstructed"
            and cid in eligible
            and expect == chain["sequence_sha256"]
            and len(sequence) == 464,
            f"{name}: frozen assay-chain identity changed",
        )
        require(
            public.id == accession == meta["deposited_protein_accession"]
            and len(public.seq) == meta["deposited_protein_length"] == 458
            and sha256(str(public.seq).encode()).hexdigest() == meta["deposited_protein_sha256"]
            and sequence == str(public.seq) + "HHHHHH",
            f"{name}: public CDS portion and assay-chain reconstruction differ",
        )
        sequences[name] = sequence
        tasks[name] = {
            "construct_id": cid,
            "sequence_sha256": expect,
            "pilot_rank": rank,
            "public_cds_protein": f"https://www.ncbi.nlm.nih.gov/protein/{accession}",
            "public_cds_fasta_sha256": digest(fasta),
            "public_cds_nucleotide": meta["deposited_nucleotide_accession"],
            "assay_chain_evidence": "458-aa partial CDS plus six expression-tag residues",
            "publication": PAPER,
        }
    return freeze, sequences, tasks


def check_coordinate_reference(path, sequences):
    cif = MMCIF2Dict(str(path))
    require(
        cif["_entity_poly.entity_id"] == ["1"] and cif["_entity_poly.pdbx_strand_id"] == ["A"],
        "Wrong 4A05 polymer",
    )
    parent = sequences["CtCel6A_FL"]
    polymer = "".join(cif["_entity_poly.pdbx_seq_one_letter_code_can"][0].split())
    require(
        len(polymer) == EXPECTED_PDB_LENGTH
        and parent.find(polymer) == CORE_START - 1
        and parent.count(polymer) == 1,
        "4A05 no longer matches exactly one parent-core interval",
    )
    modeled = set()
    for chain, index, atom, series in zip(
        cif["_atom_site.label_asym_id"],
        cif["_atom_site.label_seq_id"],
        cif["_atom_site.label_atom_id"],
        cif["_atom_site.pdbx_PDB_model_num"],
        strict=True,
    ):
        if chain == "A" and atom == "CA" and series == "1":
            modeled.add(int(index))
    require(modeled and min(modeled) >= 1 and max(modeled) <= len(polymer), "Invalid 4A05 mask")
    geometry = {}
    for name, sequence in sequences.items():
        differences = [
            i for i, (a, b) in enumerate(zip(parent, sequence, strict=True), 1) if a != b
        ]
        exact_ca = [
            CORE_START + i - 1
            for i in sorted(modeled)
            if polymer[i - 1] == sequence[CORE_START + i - 2]
        ]
        geometry[name] = {
            "reference": EXPERIMENTAL_CORE,
            "label_asym_id": "A",
            "cif_sha256": digest(path),
            "reference_type": "independent_wild_type_catalytic_core",
            "label_seq_position_to_assay_offset": CORE_START - 1,
            "polymer_assay_span_1based": [CORE_START, CORE_START + len(polymer) - 1],
            "polymer_residues": len(polymer),
            "ca_coordinates": len(modeled),
            "same_residue_ca_coordinates": len(exact_ca),
            "equal_residue_ca_query_indices_1based": exact_ca,
            "assay_variant_sites_1based": differences,
            "paper_variant_sites_1based": [i + 18 for i in differences],
            "reference_uniprot": cif["_struct_ref.pdbx_db_accession"][0],
            "reference_archive_taxonomy_id": cif["_entity_src_gen.pdbx_gene_src_ncbi_taxonomy_id"][
                0
            ],
            "reference_archive_submitted_organism": cif[
                "_entity_src_gen.pdbx_gene_src_scientific_name"
            ][0],
        }
    require(
        [r["paper_variant_sites_1based"] for r in geometry.values()]
        == [[173, 200], [200], [], [173]],
        "Paper/assay variant crosswalk changed",
    )
    return geometry


def write_projections(output, projections, tasks, crosswalk):
    for name, (rows, mapped) in projections.items():
        a3m = output / f"{name}.a3m"
        query_width = len(rows[0][1])
        require(
            query_width == 464 and all(len(r) == 464 for _, r in rows),
            "Projection changed full assay-chain axes",
        )
        a3m.write_text("".join(f">{key}\n{row}\n" for key, row in rows), encoding="ascii")
        support = [sum(row[i] != "-" for _, row in rows[1:]) for i in range(query_width)]
        task = tasks[name]
        task.update(
            {
                "a3m": a3m.name,
                "a3m_sha256": digest(a3m),
                "rows": len(rows),
                "query_residues": query_width,
                "mapped_profile_residues": mapped,
                "homolog_covered_residues": sum(bool(v) for v in support),
                "homolog_support_per_query_residue": support,
                "neff_identity_80pct": identity_neff([row for _, row in rows], 0.7 * mapped),
                "coordinate_reference_scope": "partial crystallographic WT core",
                "coordinate_reference_unpaired_chain_residues": query_width - EXPECTED_PDB_LENGTH,
                "coordinate_reference_same_residue_ca": crosswalk[name][
                    "same_residue_ca_coordinates"
                ],
                "seed_ids": [key for key, _ in rows[1:]],
            }
        )
        print(
            f"{name}: {len(rows)} rows, {task['homolog_covered_residues']}/{query_width} "
            f"chain positions with seed support, Neff={task['neff_identity_80pct']:.2f}"
        )


def run(root, output, seed_path, hmm_path):
    references = output / "public-reference"
    freeze, sequences, tasks = check_targets(root, references)
    crosswalk = check_coordinate_reference(references / "4A05.cif", sequences)
    profile, seed_size, homologs = read_seed(seed_path, hmm_path)
    projections = project(profile, sequences, homologs)
    write_projections(output, projections, tasks, crosswalk)
    write_json(output / "4A05_coordinate_crosswalk.json", crosswalk)
    provenance = {
        "source_url": SEED_URL,
        "seed_sha256": digest(seed_path),
        "profile_sha256": digest(hmm_path),
        "pfam_accession": PROFILE,
        "seed_rows": seed_size,
        "candidate_seed_rows": len(homologs),
        "frozen_snapshot_manifest_sha256": freeze["snapshot_manifest_sha256"],
        "eligibility": "published industrial GH6 cellulose conversion cohort",
        "projection": "Local profile match states on the full assay-chain query axis",
        "coordinate_crosswalk_sha256": digest(output / "4A05_coordinate_crosswalk.json"),
    }
    write_json(
        output / "input_manifest.json",
        {**provenance, "tasks": {name: tasks[name] for name in COMPARE}},
    )
    write_json(output / "all_four_verified_inputs.json", {**provenance, "tasks": tasks})


if __name__ == "__main__":
    argp = argparse.ArgumentParser(description=__doc__)
    for key in ("training_root", "output", "seed", "profile"):
        argp.add_argument(key, type=Path)
    args = argp.parse_args()
    run(args.training_root, args.output, args.seed, args.profile)
