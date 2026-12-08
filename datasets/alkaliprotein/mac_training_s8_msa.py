"""Prepare two published BPN' assay chains with a reviewed local S8 seed alignment."""

import argparse
import gzip
import json
from hashlib import sha256
from pathlib import Path

from build_dataset import digest
from mac_training_af2_public_msa import ALPHABET, identity_neff, project_query
from mac_training_baselines import read_table
from mac_training_gh10_msa import project
from mac_training_reference_catalogue import polymer_chains
from verify_dataset import require

PFAM = "PF00082.29"
SOURCE = "https://www.ebi.ac.uk/interpro/wwwapi/entry/pfam/PF00082/"
PAPER = "https://doi.org/10.1093/protein/1.4.319"
PATENT = "https://patents.google.com/patent/US5700676A/en"
PARENT_ID = "ct-ad553ac3626fa6832b7d17ba"
TARGETS = {
    "BPN_M50F_I107V_K213R": (
        5,
        "ct-0cd4bb5c5ffe4fab07f59602",
        "409cdf41c3be5edf9a198452b61ad0bb94af3812c8c059e5122feddba82c1dcc",
        [(50, "M", "F"), (107, "I", "V"), (213, "K", "R")],
    ),
    "BPN_M50F": (
        24,
        "ct-a25a88ba4314ffe2b8ad48fd",
        "e52251f675ea3df72e5a2dc57027cce99c45297e18fc72291eabc1e6440fb596",
        [(50, "M", "F")],
    ),
}
SEED_REFERENCES = {
    "ISP1_BACSU": ("P11018", "Bacillus subtilis strain 168"),
    "SUBV_BACSU": ("P29141", "Bacillus subtilis strain 168"),
    "SUBE_BACSU": ("P16396", "Bacillus subtilis strain 168"),
    "SUBF_BACSU": ("P16397", "Bacillus subtilis strain 168"),
    "SUBN_BACNA": ("P35835", "Bacillus subtilis subsp. natto"),
    "ELYA_ALKAL": ("P27693", "Bacillus alcalophilus"),
    "ELYA_HALH5": ("P41363", "Halalkalibacterium halodurans C-125"),
}


def verify_constructs(root, output):
    from Bio import SeqIO
    from Bio.PDB.MMCIF2Dict import MMCIF2Dict

    views = root / "views"
    manifest = json.loads((views / "views_manifest.json").read_text(encoding="utf-8"))
    by_id = {row["construct_id"]: row for row in read_table(views, "constructs.csv", manifest)}
    (parent,) = json.loads(by_id[PARENT_ID]["chains_json"])
    wt = parent["sequence"]
    crystal_path = root / "structure" / "mmcif" / "2ST1.cif"
    crystal = MMCIF2Dict(str(crystal_path))
    require(
        crystal["_entry.id"] == ["2ST1"] and "MSO" not in crystal["_atom_site.label_comp_id"],
        "2ST1 is not the expected unmodified WT reference",
    )
    precursor = SeqIO.read(output / "P00782.fasta", "fasta")
    require(
        precursor.id == "P00782"
        and len(precursor) == 382
        and str(precursor.seq[107:382]) == wt == polymer_chains(crystal)["A"],
        "2ST1 chain A differs from the public mature BPN' precursor mapping",
    )
    observed = read_table(views, "observations.csv", manifest)
    chains = {"BPN_WT": wt}
    for name, (_, construct, expected_hash, expected_diffs) in TARGETS.items():
        row = by_id[construct]
        (chain,) = json.loads(row["chains_json"])
        sequence = chain["sequence"]
        diffs = [(i, a, b) for i, (a, b) in enumerate(zip(wt, sequence, strict=True), 1) if a != b]
        require(
            row["sequence_status"] == "verified_reconstructed"
            and len(sequence) == 275
            and sha256(sequence.encode()).hexdigest() == chain["sequence_sha256"] == expected_hash
            and diffs == expected_diffs,
            f"{name}: published substitutions or complete reconstructed chain differ",
        )
        records = [r for r in observed if r["construct_id"] == construct]
        require(
            len(records) == 3
            and all(
                r["study_id"] == "10.1093/protein/1.4.319"
                and r["family_id"] == "S8"
                and r["source_id"] == "US5700676"
                and r["source_locator"].startswith("Fig. 33")
                and r["model_eligible"] == "true"
                for r in records
            ),
            f"{name}: published assay provenance differs",
        )
        chains[name] = sequence
    return chains, manifest["snapshot_manifest_sha256"], digest(crystal_path)


def prepare(root):
    from pyhmmer import easel, hmmer, plan7

    output = root / "structure-pilot-audit" / "s8-msa"
    queries, snapshot, parent_hash = verify_constructs(root, output)
    seed_path = output / "PF00082.seed.sto.gz"
    profile_path = output / "PF00082.hmm"
    with gzip.open(seed_path, "rb") as gz, easel.MSAFile(gz, format="stockholm") as f:
        seed = f.read()
    with plan7.HMMFile(profile_path) as f:
        model = f.read()
    require(
        seed.accession == model.accession == PFAM and len(seed.sequences) == model.nseq,
        "S8 seed and HMM family/version differ",
    )
    reviewed = {
        name: "".join(c for c in row.upper() if c in ALPHABET)
        for name, row in zip(seed.names, seed.alignment, strict=True)
        if name.split("/")[0] in SEED_REFERENCES
    }
    require(len(reviewed) == len(SEED_REFERENCES), "Approved public seed membership differs")
    wt_rows, _ = project(model, {"BPN_WT": queries["BPN_WT"]}, reviewed)["BPN_WT"]

    digital = [
        easel.TextSequence(name=k.encode(), sequence=s).digitize(model.alphabet)
        for k, s in queries.items()
    ]
    (hits,) = tuple(hmmer.hmmsearch([model], digital, bit_cutoffs="gathering"))
    require({hit.name for hit in hits.included} == queries.keys(), "Missing S8 gathering-score hit")
    aligned = hmmer.hmmalign(model, digital, trim=False, all_consensus_cols=True)
    maps = {
        name: project_query(queries[name], aligned.reference, row)
        for name, row in zip(aligned.names, aligned.alignment, strict=True)
    }
    shared = {
        cols[0]
        for cols in zip(*maps.values(), strict=True)
        if cols[0] is not None and len(set(cols)) == 1
    }
    homologs = [
        (key, "".join(aa if i in shared else "-" for i, aa in enumerate(row)))
        for key, row in wt_rows[1:]
    ]
    support = [sum(seq[i] != "-" for _, seq in homologs) for i in range(275)]
    tasks = {}
    for name, (rank, construct, expected_hash, diffs) in TARGETS.items():
        rows = [(name, queries[name]), *homologs]
        path = output / f"{name}.a3m"
        path.write_text("".join(f">{key}\n{seq}\n" for key, seq in rows), encoding="ascii")
        tasks[name] = {
            "formal_rank": rank,
            "construct_id": construct,
            "sequence_sha256": expected_hash,
            "a3m": path.name,
            "a3m_sha256": digest(path),
            "rows": len(rows),
            "query_residues": 275,
            "homolog_covered_residues": sum(bool(n) for n in support),
            "homolog_support_per_query_residue": support,
            "published_positions_with_homolog_rows": {str(i): support[i - 1] for i, _, _ in diffs},
            "neff_identity_80pct": identity_neff([seq for _, seq in rows], 0.7 * len(shared)),
        }
    manifest = {
        "frozen_snapshot_manifest_sha256": snapshot,
        "pfam_accession": PFAM,
        "profile_url": SOURCE + "?annotation=hmm",
        "source_url": SOURCE + "?annotation=alignment:seed",
        "seed_sha256": digest(seed_path),
        "profile_sha256": digest(profile_path),
        "seed_rows": len(seed.sequences),
        "public_seed_references": {
            k: {
                "accession": v[0],
                "organism": v[1],
                "source_url": f"https://www.uniprot.org/uniprotkb/{v[0]}/entry",
            }
            for k, v in SEED_REFERENCES.items()
        },
        "source_publication": PAPER,
        "fig33_assay_and_genotypes": PATENT,
        "parent_reference": {
            "pdb": "2ST1",
            "chain": "A",
            "sha256": parent_hash,
            "source": "https://www.rcsb.org/structure/2ST1",
            "public_precursor_source": "https://alphafold.ebi.ac.uk/api/prediction/P00782",
            "public_precursor_sha256": digest(output / "P00782.fasta"),
            "mature_precursor_positions": [108, 382],
        },
        "profile_gathering_hits": {
            hit.name: {"score": hit.score, "evalue": hit.evalue} for hit in hits.included
        },
        "projection": (
            "Project only profile states assigned to the same query coordinate across both "
            "variants and the exact untreated WT parent. Leave other homolog columns as gaps."
        ),
        "inference": "prepared_only",
        "tasks": tasks,
    }
    (output / "input_manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    print(
        {
            name: {
                k: t[k]
                for k in (
                    "rows",
                    "homolog_covered_residues",
                    "published_positions_with_homolog_rows",
                    "neff_identity_80pct",
                )
            }
            for name, t in tasks.items()
        }
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("training_root", type=Path)
    args = parser.parse_args()
    prepare(args.training_root)
