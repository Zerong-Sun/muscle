"""Project vetted public PF00457 seed homologs onto both complete GH11 queries."""

import argparse
import gzip
import json
from itertools import combinations
from pathlib import Path

from build_dataset import digest
from mac_training_af2_pilot import FORMAL_GH11_TARGETS, pilot_inputs
from pyhmmer import easel, hmmer, plan7
from verify_dataset import require

SOURCE_URL = "https://www.ebi.ac.uk/interpro/wwwapi/entry/pfam/PF00457/?annotation=alignment:seed"
PFAM = "PF00457"
# Public seed references from the reviewed enzyme, fermentation and environmental taxa.
SEED_REFERENCES = frozenset(
    (
        "XYN1_TRIR6",
        "XYN2_TRIR6",
        "XYNA_BACSU",
        "Q2UFR7_ASPOR",
        "A0A146FC41_ASPKA",
        "XYNC_STRCO",
        "C9Z2V1_STRSW",
        "D5UGI1_CELFN",
        "F4H710_CELFA",
        "B3PIN1_CELJU",
        "B8I7X1_RUMCH",
        "B8I371_RUMCH",
        "G9NQ12_TRIA2",
        "Q9KEF3_HALH5",
        "G2QUC8_THETT",
        "G2QV82_THETT",
        "G2QWT6_THETT",
        "G0S9X3_THET3",
        "G2Q4S6_THET4",
        "G2Q4M3_THET4",
    )
)
ALPHABET = set("ACDEFGHIKLMNPQRSTVWY")


def allowed_alignment_seed(raw, source_rows, version):
    require(raw.accession == version, "Pfam seed accession/version differs from HMM")
    selected = {}
    for idx, sequence in enumerate(raw.sequences):
        reference = sequence.name.split("/")[0]
        if reference in SEED_REFERENCES:
            selected[sequence.name] = "".join(c for c in source_rows[idx].upper() if c.isalpha())
    require(len(selected) == len(SEED_REFERENCES), "Expected reviewed seed accessions are missing")
    return selected


def project_query(query, rf, aligned):
    profile_cols = []
    query_pos = -1
    for is_match, symbol in zip(rf, aligned, strict=True):
        if symbol.isalpha():
            query_pos += 1
            require(symbol.upper() == query[query_pos], "Query coordinate changed during alignment")
        if is_match == "x":
            profile_cols.append(query_pos if symbol.isalpha() else None)
    require(query_pos + 1 == len(query), "Aligned query did not retain the complete chain")
    return profile_cols


def identity_neff(rows, min_joint):
    degree = [1] * len(rows)
    for i, j in combinations(range(len(rows)), 2):
        shared = [
            (a, b) for a, b in zip(rows[i], rows[j], strict=True) if a in ALPHABET and b in ALPHABET
        ]
        if len(shared) >= min_joint and sum(a == b for a, b in shared) / len(shared) >= 0.8:
            degree[i] += 1
            degree[j] += 1
    return sum(1 / neighbors for neighbors in degree)


def run(root, seed_path, profile_path, formal_queue=False):
    chains, frozen = pilot_inputs(root / "views", FORMAL_GH11_TARGETS if formal_queue else None)
    with plan7.HMMFile(profile_path) as handle:
        profile = handle.read()
    require(profile.accession.split(".")[0] == PFAM, "Only the GH11 seed profile is supported")
    with gzip.open(seed_path, "rb") as packed:
        with easel.MSAFile(packed, format="stockholm") as handle:
            seed = handle.read()
    selected = allowed_alignment_seed(seed, seed.alignment, profile.accession)
    target_sequences = {name: row["sequence"] for name, row in chains.items()}
    sequences = [
        easel.TextSequence(name=name.encode(), sequence=seq).digitize(profile.alphabet)
        for name, seq in {**target_sequences, **selected}.items()
    ]
    aligned = hmmer.hmmalign(profile, sequences, trim=False, all_consensus_cols=True)
    rf = aligned.reference
    require(rf.count("x") == profile.M, "Missing Pfam profile-state columns")
    by_name = dict(zip(aligned.names, aligned.alignment, strict=True))
    profile_seeds = {
        name: [symbol for state, symbol in zip(rf, by_name[name], strict=True) if state == "x"]
        for name in selected
    }
    alignment_manifest = {
        "source_url": SOURCE_URL,
        "seed_sha256": digest(seed_path),
        "profile_sha256": digest(profile_path),
        "pfam_accession": profile.accession,
        "seed_rows": len(seed.sequences),
        "candidate_seed_rows": len(selected),
        "projection": (
            "HMMER profile-state columns only; homolog insertions discarded, "
            "unpaired target extensions retain their residues and get gaps in homolog rows"
        ),
        "frozen_snapshot_manifest_sha256": frozen["snapshot_manifest_sha256"],
        "eligibility": "verified public Xyn11A-LC GH11 enzyme cohort",
        "tasks": {},
    }
    output = (
        root / "structure-pilot-audit" / "gh11-formal-msa"
        if formal_queue
        else root / "af2-public-msa"
    )
    output.mkdir(parents=True, exist_ok=True)
    shared_rows = None
    for name, query in target_sequences.items():
        mapping = project_query(query, rf, by_name[name])
        if shared_rows is None:
            shared_rows = mapping
        require(mapping == shared_rows, "Variant query and parent profile mappings differ")
        profile_positions = [i for i in mapping if i is not None]
        rows = [(name, query)]
        seen = {query}
        for seed_name, states in profile_seeds.items():
            projection = ["-"] * len(query)
            for pos, symbol in zip(mapping, states, strict=True):
                if pos is not None and symbol.upper() in ALPHABET:
                    projection[pos] = symbol.upper()
            seq = "".join(projection)
            coverage = sum(a != "-" for a in seq)
            if coverage >= 0.75 * len(profile_positions) and seq not in seen:
                rows.append((seed_name, seq))
                seen.add(seq)
        require(len(rows) > 2, "Too few verified seed homolog rows for an MSA")
        a3m_path = output / f"{name}.a3m"
        a3m_path.write_text("".join(f">{rid}\n{seq}\n" for rid, seq in rows), encoding="ascii")
        support = [sum(row[i] != "-" for _, row in rows[1:]) for i in range(len(query))]
        alignment_manifest["tasks"][name] = {
            "construct_id": chains[name]["construct_id"],
            "sequence_sha256": chains[name]["sequence_sha256"],
            "a3m": a3m_path.name,
            "a3m_sha256": digest(a3m_path),
            "rows": len(rows),
            "query_residues": len(query),
            "mapped_profile_residues": len(profile_positions),
            "homolog_covered_residues": sum(n > 0 for n in support),
            "homolog_support_per_query_residue": support,
            "neff_identity_80pct": identity_neff(
                [row for _, row in rows],
                min_joint=0.7 * len(profile_positions),
            ),
            "seed_ids": [rid for rid, _ in rows[1:]],
        }
    metadata = output / "input_manifest.json"
    metadata.write_text(json.dumps(alignment_manifest, indent=2) + "\n", encoding="utf-8")
    print(
        {
            key: {
                k: v
                for k, v in task.items()
                if k in ("rows", "mapped_profile_residues", "neff_identity_80pct")
            }
            for key, task in alignment_manifest["tasks"].items()
        }
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("training_root", type=Path)
    parser.add_argument("seed", type=Path)
    parser.add_argument("profile", type=Path)
    parser.add_argument("--formal-queue", action="store_true")
    args = parser.parse_args()
    run(args.training_root, args.seed, args.profile, args.formal_queue)
