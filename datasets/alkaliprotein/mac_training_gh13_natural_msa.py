"""Audit public mature Amy707 chains and add natural full-chain GH13 MSA references."""

import argparse
import gzip
import json
import re
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory

from Bio import Align, SeqIO
from Bio.Align import substitution_matrices
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from Bio.Seq import Seq
from Bio.SeqUtils import seq1
from build_dataset import digest
from mac_training_af2_pilot import checked_alignments, read_csv
from mac_training_af2_public_msa import ALPHABET, identity_neff, project_query
from mac_training_gh13_msa import (
    PFAM,
    PROFILE_SHA,
    SEED_SHA,
    TASKS,
    checked_parent,
    missing_intervals,
    profile_and_seed,
)
from pyhmmer import easel, hmmer, plan7
from verify_dataset import require

PATENT_DOI = "https://patents.google.com/patent/US20210189363A1/en"
PATENT_PDF = (
    "https://patentimages.storage.googleapis.com/13/9b/d5/2dd7daa2a3c0fe/US20210189363A1.pdf"
)
PATENT_SHA = "46e47bdea6ca6f2188b30fa0b91a7b893d34dfc540c7dd514bceb7d9b756a22b"
TAIL_SHA = "d7df7bad7227c325b097cbedb3668f8652669db16be11b17afcf837cffbd2774"
PATENT_RANKS = {
    "Amy707_3156D": (3, "ct-11f6f10b68ceb2d7047c954e", 483, 155, 11, 5),
    "Amy707_2170D": (11, "ct-527616d920aee4bb90c3f4b9", 483, 153, 9, 3),
    "Amy707_4037D": (20, "ct-64c5b0b1867a9c31edc54f69", 483, 154, 10, 4),
    "Amy707_3915D": (23, "ct-65df621bbb825cb1d19b291e", 482, 156, 12, 6),
}
AMYK_RANKS = {
    "AmyK38_R168P": (16, TASKS["AmyK38_R168P"], 480),
    "AmyK38_Y169P": (25, "ct-6daf6af86a6debf9105cb963", 480),
    "AmyK38_WT": (None, TASKS["AmyK38_WT"], 480),
}
NATURAL = {
    "P00692": "0fe7104d79b2a7eefc3a441cc711d64d1404963d91ad7d425743d1b639f4e90e",
    "P06278": "35363e0ad2d0ed26ab6986e9995d9923ddfcae854bde7f78ea9f36f168b8feeb",
    "P06279": "2ca3485aaa42f75c8e65ffb78f6baab2d77f1697fb1c9b2e811601aa0f6e1c13",
}
GAP_SCORES = ((-11, -1), (-10, -0.5))


def inventory(root, scope, study, source_id=None):
    view = root / "views"
    manifest_path = view / "views_manifest.json"
    meta = json.loads(manifest_path.read_text(encoding="utf-8"))
    for file in ("observations.csv", "constructs.csv", "pfam_hits.csv"):
        require(digest(view / file) == meta["tables"][file]["sha256"], f"Frozen {file} changed")
    eligible = {
        row["construct_id"]
        for row in read_csv(view / "observations.csv")
        if row["study_id"] == study
        and row["family_id"] == "GH13"
        and row["model_eligible"] == "true"
        and (source_id is None or row["source_id"] == source_id)
    }
    constructs = {row["construct_id"]: row for row in read_csv(view / "constructs.csv")}
    rows = {}
    for name, (_, construct, length, *_) in scope.items():
        require(construct in eligible, f"{name}: outside the frozen assay scope")
        (row,) = json.loads(constructs[construct]["chains_json"])
        sequence = row["sequence"]
        require(
            set(sequence) <= ALPHABET and len(sequence) == length, f"{name}: full chain differs"
        )
        require(
            sha256(sequence.encode("ascii")).hexdigest() == row["sequence_sha256"],
            f"{name}: chain digest differs",
        )
        rows[name] = row
    return rows, meta["snapshot_manifest_sha256"], digest(manifest_path)


def patent_evidence(path, chains):
    import pymupdf

    require(digest(path) == PATENT_SHA, "Published US20210189363A1 PDF differs")
    page_text = []
    with pymupdf.open(path) as doc:
        for index in (10, 11):
            page = doc[index]
            width, height = page.rect.width, page.rect.height
            for left, right in ((0, width / 2), (width / 2, width)):
                clip = pymupdf.Rect(left, 60, right, height - 15)
                page_text.append(page.get_text(clip=clip, sort=True))
        assay = doc[22].get_text()
    text = "\n".join(page_text)
    assay_compact = re.sub(r"\s+", "", assay)
    proof = {}
    for name, (rank, _, length, section, cds_id, protein_id) in PATENT_RANKS.items():
        record = re.search(rf"0{section}\s*\](.*?)(?=0{section + 1}\s*\])", text, re.S)
        require(record is not None, f"Patent mature sequence section missing: {name}")
        paragraph = record.group(1)
        label = name.replace("_", "-")
        require(
            label in paragraph and label in assay_compact and "ResidualActivity" in assay_compact,
            f"Patent sample label differs: {label}",
        )
        require(
            re.search(rf"SEQ ID NO\s*:\s*{cds_id}\s*:", paragraph),
            f"Patent mature SEQ ID differs: {label}",
        )
        source = paragraph.split(":", 2)[-1]
        coding = "".join(
            line.strip()
            for line in source.splitlines()
            if re.fullmatch(r"[ACGT]{2,}", line.strip())
        )
        translated = str(Seq(coding).translate())
        require(
            translated == chains[name]["sequence"] + "*",
            f"Mature protein differs from frozen {label}",
        )
        proof[name] = {
            "pilot_rank": rank,
            "mature_protein_seq_id": protein_id,
            "mature_cds_seq_id": cds_id,
            "source_paragraph": f"0{section}",
            "pdf_pages_mature_cds": [11, 12],
            "assay_locator": "Example 3 Table 2, PDF page 23",
            "matched_assay_name": label,
            "exact_frozen_mature_protein": True,
            "mature_residues": length,
        }
    return proof


def natural_mature_refs(ref_dir):
    rows, info = {}, {}
    for accession, checksum in NATURAL.items():
        source = ref_dir / f"{accession}.gp"
        require(digest(source) == checksum, f"Reference source differs: {accession}")
        record = SeqIO.read(source, "genbank")
        (feature,) = [
            f for f in record.features if f.qualifiers.get("region_name") == ["Mature chain"]
        ]
        sequence = str(feature.extract(record.seq))
        require(set(sequence) <= ALPHABET, f"Ambiguous residue in natural {accession}")
        rows[accession] = sequence
        info[accession] = {
            "versioned_accession": record.id,
            "organism": record.annotations["organism"],
            "record_sha256": checksum,
            "mature_range_1based": [int(feature.location.start) + 1, int(feature.location.end)],
            "source_url": f"https://www.ncbi.nlm.nih.gov/protein/{record.id}",
        }
    pdb = ref_dir / "3BH4.cif"
    require(
        digest(pdb) == "f4ea064648083f1819b14b17eb846615452b09bdad73a0654346066c5de8b812",
        "3BH4 input differs",
    )
    data = MMCIF2Dict(str(pdb))
    structure_chain = "".join(
        seq1(residue)
        for label, residue in zip(
            data["_pdbx_poly_seq_scheme.asym_id"],
            data["_pdbx_poly_seq_scheme.mon_id"],
            strict=True,
        )
        if label == "A"
    )
    require(rows["P00692"] == structure_chain, "The wild-type 3BH4 chain differs from P00692")
    info["P00692"]["exact_experimental_chain"] = {
        "pdb_id": "3BH4",
        "chain": "A",
        "sha256": digest(pdb),
    }
    return rows, info


def stable_residue_pairs(query, reference):
    """Keep residue pairs shared across all optimal alignments in both score schemes."""
    potentials = []
    score_matrix = substitution_matrices.load("BLOSUM62")
    for opening, extension in GAP_SCORES:
        aligner = Align.PairwiseAligner(mode="global")
        aligner.substitution_matrix = score_matrix
        aligner.open_gap_score, aligner.extend_gap_score = opening, extension
        optimal = aligner.align(query, reference)
        require(
            len(optimal) <= 32, "Too many equally scoring alignments for an unambiguous projection"
        )
        for alignment in optimal:
            q_idx, r_idx = alignment.indices
            potentials.append(
                {(int(i), int(j)) for i, j in zip(q_idx, r_idx, strict=True) if i >= 0 and j >= 0}
            )
    paired = set.intersection(*potentials)
    return paired, len(potentials)


def trusted_projection(query, reference):
    paired, alignments = stable_residue_pairs(query, reference)
    identity = sum(query[i] == reference[j] for i, j in paired) / len(paired)
    require(
        len(paired) >= 0.80 * max(len(query), len(reference)) and identity >= 0.50,
        "Natural amylase alignment lacks broad sequence agreement",
    )
    projected = ["-"] * len(query)
    for i, j in paired:
        projected[i] = reference[j]
    return "".join(projected), {
        "identity_on_retained_pairs": identity,
        "paired_residues": len(paired),
        "query_coverage": len(paired) / len(query),
        "reference_coverage": len(paired) / len(reference),
        "optimal_alignments_examined": alignments,
    }


def annotated_alignments(profile, tail, queries, refs, seed):
    sequences = {**queries, **refs, **seed}
    digital = {
        name: easel.TextSequence(name=name.encode("ascii"), sequence=seq).digitize(profile.alphabet)
        for name, seq in sequences.items()
    }
    domains = {}
    for matches in hmmer.hmmsearch(
        [profile, tail], [digital[n] for n in queries | refs], bit_cutoffs="gathering", cpus=1
    ):
        domains[matches.query.accession] = {
            hit.name: [hit.best_domain.alignment.target_from, hit.best_domain.alignment.target_to]
            for hit in matches
            if hit.included
        }
    require(
        set(queries | refs) == domains[PFAM].keys(),
        "Query or natural reference lacks verified GH13 core",
    )
    aligned = hmmer.hmmalign(profile, list(digital.values()), trim=False, all_consensus_cols=True)
    require(aligned.reference.count("x") == profile.M, "GH13 alignment lost HMM states")
    return domains, aligned.reference, dict(zip(aligned.names, aligned.alignment, strict=True))


def projection_rows(name, query, ref_query, refs, sequences, domains, rf, aligned, existing=None):
    first, last = domains[PFAM][name]
    positions = project_query(query, rf, aligned[name])
    positions = [p if p is not None and first <= p + 1 <= last else None for p in positions]
    n_positions = sum(p is not None for p in positions)
    rows, seen = [(name, query)], {query}
    for key in sequences:
        projected = ["-"] * len(query)
        match = (c.upper() for state, c in zip(rf, aligned[key], strict=True) if state == "x")
        for pos, aa in zip(positions, match, strict=True):
            if pos is not None and aa in ALPHABET:
                projected[pos] = aa
        row = "".join(projected)
        if row not in seen and len(query) - row.count("-") >= 0.75 * n_positions:
            rows.append((key, row))
            seen.add(row)
    if existing is not None:
        rows = existing
        seen = {sequence for _, sequence in rows}
    core_support = sum(any(seq[i] != "-" for _, seq in rows[1:]) for i in range(len(query)))
    stats = {}
    for accession, reference in refs.items():
        projected, stats[accession] = trusted_projection(ref_query, reference)
        require(projected not in seen, f"Duplicate natural projected homolog: {accession}")
        rows.append((f"natural_{accession}", projected))
        seen.add(projected)
    return rows, stats, core_support


def prior_amyk38_rows(audit, name, query, snapshot, chain):
    earlier = audit / ("gh13-msa" if name == "AmyK38_R168P" else "gh13-rank25-msa")
    manifest = earlier / "input_manifest.json"
    verified = checked_alignments(manifest, {name: chain}, snapshot)
    lines = verified[name][0].splitlines()
    rows = [(key.removeprefix(">"), seq) for key, seq in zip(lines[::2], lines[1::2], strict=True)]
    require(rows[0] == (name, query), "Seed-only query differs from the natural augmentation")
    return rows, digest(manifest)


def run(root, core_path, mode):
    audit = root / "structure-pilot-audit"
    ref_dir = audit / "gh13-natural-references"
    source = PATENT_RANKS if mode == "amy707" else AMYK_RANKS
    study = "WO2019036721A2" if mode == "amy707" else "10.5458/jag.54.77"
    chains, snapshot_digest, view_digest = inventory(
        root, source, study, "US20210189363A1" if mode == "amy707" else None
    )
    if mode == "amy707":
        evidence = patent_evidence(ref_dir / "US20210189363A1.pdf", chains)
    else:
        evidence = {
            name: checked_parent(root, chains, name, substitution)
            for name, substitution in (
                ("AmyK38_R168P", (168, "R", "P")),
                ("AmyK38_Y169P", (169, "Y", "P")),
            )
        }
    refs, natural_meta = natural_mature_refs(ref_dir)
    tail_path = ref_dir / "PF02806.hmm.download"
    require(digest(tail_path) == TAIL_SHA, "PF02806 profile download differs")
    with gzip.open(tail_path, "rb") as stream, plan7.HMMFile(stream) as file:
        tail = file.read()
    require(tail.accession == "PF02806.26", "Unexpected Pfam C-terminal profile version")
    profile, _, seeds = profile_and_seed(audit / "public-seeds/PF00128.32.seed.sto", core_path)
    query_seqs = {name: chain["sequence"] for name, chain in chains.items()}
    domains, rf, aligned = annotated_alignments(profile, tail, query_seqs, refs, seeds)
    targets = {name: chain for name, chain in chains.items() if name != "AmyK38_WT"}
    output = audit / f"gh13-{mode}-natural-msa"
    status = {
        "frozen_snapshot_manifest_sha256": snapshot_digest,
        "views_manifest_sha256": view_digest,
        "seed_sha256": SEED_SHA,
        "profile_sha256": PROFILE_SHA,
        "tail_profile_sha256": TAIL_SHA,
        "pfam_gathering_cutoff_hits": domains,
        "natural_public_references": natural_meta,
        "source_verification": evidence,
        "patent_source_url": PATENT_DOI if mode == "amy707" else None,
        "patent_pdf_sha256": PATENT_SHA if mode == "amy707" else None,
        "patent_pdf_source_url": PATENT_PDF if mode == "amy707" else None,
        "projection": "PF00128 seed rows and stable full-chain alignment to three natural homologs",
        "sequence_reach_interpretation": "Coverage measures sequence support for the projection.",
        "natural_alignment_gap_scores": GAP_SCORES,
        "natural_alignment_matrix": "BLOSUM62",
        "natural_structure_context": "https://pmc.ncbi.nlm.nih.gov/articles/PMC2815676/",
        "inference": "not_run",
        "tasks": {},
    }
    with TemporaryDirectory(dir=audit) as directory:
        stage = Path(directory)
        for name, row in targets.items():
            query = query_seqs[name]
            ref_query = query_seqs.get("AmyK38_WT", query)
            existing, previous_sha = (None, None)
            if mode == "amyk38":
                existing, previous_sha = prior_amyk38_rows(audit, name, query, snapshot_digest, row)
            rows, stats, core = projection_rows(
                name, query, ref_query, refs, seeds, domains, rf, aligned, existing
            )
            a3m = stage / f"{name}.a3m"
            a3m.write_text("".join(f">{key}\n{seq}\n" for key, seq in rows), encoding="ascii")
            support = [sum(seq[i] != "-" for _, seq in rows[1:]) for i in range(len(query))]
            site = {"AmyK38_R168P": 168, "AmyK38_Y169P": 169}.get(name)
            status["tasks"][name] = {
                "construct_id": source[name][1],
                "pilot_rank": source[name][0],
                "sequence_sha256": row["sequence_sha256"],
                "a3m": a3m.name,
                "a3m_sha256": digest(a3m),
                "rows": len(rows),
                "query_residues": len(query),
                "seed_only_covered_residues": core,
                "homolog_covered_residues": sum(n > 0 for n in support),
                "homolog_support_per_query_residue": support,
                "unsupported_intervals_1based_inclusive": missing_intervals(support),
                "natural_reference_alignments": stats,
                "prior_seed_only_input_manifest_sha256": previous_sha,
                "assay_variant_site_1based": site,
                "direct_msa_support_at_assay_site": support[site - 1] if site is not None else None,
                "neff_identity_80pct": identity_neff(
                    [seq for _, seq in rows], min_joint=0.7 * core
                ),
            }
        manifest = stage / "input_manifest.json"
        manifest.write_text(json.dumps(status, indent=2) + "\n", encoding="utf-8")
        checked_alignments(manifest, targets, snapshot_digest)
        output.mkdir(parents=True, exist_ok=True)
        for item in status["tasks"].values():
            (stage / item["a3m"]).replace(output / item["a3m"])
        manifest.replace(output / manifest.name)
    print(
        {
            name: (item["rows"], item["homolog_covered_residues"])
            for name, item in status["tasks"].items()
        }
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("training_root", type=Path)
    parser.add_argument("profile", type=Path)
    parser.add_argument("--mode", choices=("amy707", "amyk38"), required=True)
    args = parser.parse_args()
    run(args.training_root, args.profile, args.mode)
