"""Prepare published ALP I and Sendai detergent-protease pilot inputs."""

import argparse
import csv
import gzip
import json
from collections import defaultdict
from hashlib import sha256
from pathlib import Path

from Bio import SeqIO
from Bio.Align import PairwiseAligner, substitution_matrices
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from build_report_views import digest
from mac_training_af2_public_msa import ALPHABET, identity_neff, project_query
from mac_training_baselines import read_table
from mac_training_gh10_msa import project
from mac_training_s8_msa import PFAM, SEED_REFERENCES, SOURCE
from pyhmmer import easel, hmmer, plan7
from verify_dataset import require

DOI = "10.1046/j.1432-1033.2002.03153.x"
PARENTS = {
    "ALPI": ("BAA06158.1", 103, 374, "NKS-21", "https://pubmed.ncbi.nlm.nih.gov/7765893/"),
    "Sendai": ("BAA06157.1", 114, 382, "G-825-6", "https://pubmed.ncbi.nlm.nih.gov/7605625/"),
}
TARGETS = {
    "ALPI_Y269A": (13, "ct-33bdbf073a2f9caf27e37967", "ALPI", 269, "Y", "A"),
    "ALPI_D266N": (18, "ct-74ba2c5cc90309f782ab2d6b", "ALPI", 266, "D", "N"),
    "Sendai_N263D": (22, "ct-7b80e2a03ac83714872919b2", "Sendai", 263, "N", "D"),
}
NATURAL_HOMOLOGS = {
    "1MPT": ("Q99405", "Bacillus clausii", "M-protease KSM-K16"),
    "1SVN": ("P29600", "Bacillus lentus", "Savinase"),
}


def write_json(path, obj):
    path.write_text(json.dumps(obj, indent=2) + "\n", encoding="utf-8")


def check_sources(root, output):
    refs = output / "public-reference"
    views = root / "views"
    frozen = json.loads((views / "views_manifest.json").read_text(encoding="utf-8"))
    with (root / "structure/structure_pilot_manifest.csv").open(encoding="utf-8", newline="") as f:
        pilot = {row["construct_id"]: row for row in csv.DictReader(f)}
    constructs = {r["construct_id"]: r for r in read_table(views, "constructs.csv", frozen)}
    measured = defaultdict(list)
    for row in read_table(views, "observations.csv", frozen):
        if row["model_eligible"] == "true" and row["study_id"] == DOI and row["family_id"] == "S8":
            measured[row["construct_id"]].append(row["observation_id"])
    parents, evidence = {}, {}
    for group, (accession, start, end, strain, citation) in PARENTS.items():
        path = refs / f"{accession.split('.')[0]}.gb"
        record = SeqIO.read(path, "genbank")
        (mature,) = [part for part in record.features if part.type == "mat_peptide"]
        (taxon,) = [part for part in record.features if part.type == "source"]
        require(
            record.id == accession
            and mature.location.start + 1 == start
            and mature.location.end == end
            and taxon.qualifiers["strain"] == [strain],
            f"{group}: published parent mature peptide annotations changed",
        )
        parents[group] = str(mature.extract(record.seq))
        evidence[group] = {
            "precursor_accession": accession,
            "source_strain": strain,
            "precursor_mature_span_1based": [start, end],
            "public_record_sha256": digest(path),
            "source": f"https://www.ncbi.nlm.nih.gov/protein/{accession}",
            "sequence_publication": citation,
        }
    chains, tasks = {}, {}
    for name, (rank, cid, group, position, before, after) in TARGETS.items():
        row = constructs[cid]
        (chain,) = json.loads(row["chains_json"])
        target = chain["sequence"]
        parent = parents[group]
        h = sha256(target.encode("ascii")).hexdigest()
        changes = [
            (i, a, b) for i, (a, b) in enumerate(zip(parent, target, strict=True), 1) if a != b
        ]
        require(
            row["sequence_status"] == "verified_complete"
            and measured[cid]
            and int(pilot[cid]["pilot_rank"]) == rank
            and h == pilot[cid]["input_fasta_id"] == chain["sequence_sha256"]
            and changes == [(position, before, after)],
            f"{name}: complete assay chain or published substitution changed",
        )
        chains[name] = target
        tasks[name] = {
            "formal_rank": rank,
            "construct_id": cid,
            "sequence_sha256": h,
            "query_residues": len(target),
            "measured_observation_ids": sorted(measured[cid]),
            "parent_reference": evidence[group],
            "published_site_1based": position,
        }
    return frozen, parents, chains, tasks


def approved_profile(previous):
    seed_path = previous / "PF00082.seed.sto.gz"
    profile_path = previous / "PF00082.hmm"
    pin = json.loads((previous / "input_manifest.json").read_text(encoding="utf-8"))
    require(
        pin["seed_sha256"] == digest(seed_path) and pin["profile_sha256"] == digest(profile_path),
        "Previously reviewed Pfam files changed",
    )
    with gzip.open(seed_path, "rb") as gz, easel.MSAFile(gz, format="stockholm") as handle:
        seed = handle.read()
    with plan7.HMMFile(profile_path) as handle:
        profile = handle.read()
    require(
        seed.accession == profile.accession == PFAM and len(seed.sequences) == profile.nseq,
        "Pfam version mismatch",
    )
    reviewed = {
        name: "".join(c for c in row.upper() if c in ALPHABET)
        for name, row in zip(seed.names, seed.alignment, strict=True)
        if name.split("/")[0] in SEED_REFERENCES
    }
    require(len(reviewed) == len(SEED_REFERENCES), "Reviewed S8 seed set changed")
    return profile, reviewed, pin


def seeds_on_shared_axis(profile, reviewed, parent, variants):
    parent_id = "mature_parent"
    queries = {parent_id: parent, **variants}
    sequences = [
        easel.TextSequence(name=key.encode(), sequence=value).digitize(profile.alphabet)
        for key, value in queries.items()
    ]
    (hits,) = hmmer.hmmsearch([profile], sequences, bit_cutoffs="gathering", cpus=1)
    require({hit.name for hit in hits.included} == set(queries), "Published chain must match S8")
    aln = hmmer.hmmalign(profile, sequences, trim=False, all_consensus_cols=True, cpus=1)
    mappings = [
        project_query(queries[name], aln.reference, alignment)
        for name, alignment in zip(aln.names, aln.alignment, strict=True)
    ]
    shared = {
        points[0]
        for points in zip(*mappings, strict=True)
        if points[0] is not None and len(set(points)) == 1
    }
    seed_rows, _ = project(profile, {parent_id: parent}, reviewed)[parent_id]
    return [
        (name, "".join(symbol if pos in shared else "-" for pos, symbol in enumerate(row)))
        for name, row in seed_rows[1:]
    ]


def archive_sequences(directory):
    results = {}
    annotations = {}
    for pdb, (uniprot, organism, title) in NATURAL_HOMOLOGS.items():
        path = directory / f"{pdb}.cif"
        cif = MMCIF2Dict(str(path))
        native = cif.get("_entity_src_nat.pdbx_organism_scientific", [])
        recombinant = cif.get("_entity_src_gen.pdbx_gene_src_scientific_name", [])
        require(
            cif["_entry.id"] == [pdb]
            and cif["_entity_poly.pdbx_strand_id"] == ["A"]
            and cif["_struct_ref.pdbx_db_accession"] == [uniprot]
            and organism in native + recombinant,
            f"{pdb}: native industrial reference changed",
        )
        sequence = "".join(cif["_entity_poly.pdbx_seq_one_letter_code_can"][0].split())
        require(len(sequence) == 269 and set(sequence) <= ALPHABET, "Unexpected mature sequence")
        results[pdb] = sequence
        annotations[pdb] = {
            "name": title,
            "organism": organism,
            "uniprot": uniprot,
            "source": f"https://www.rcsb.org/structure/{pdb}",
            "coordinate_sha256": digest(path),
            "use": "mature homolog sequence augmentation only",
        }
    return results, annotations


def concordant_maps(query, homolog):
    """Use residue pairs shared across all optimal alignments in two scoring schemes."""
    settings = (
        dict(match_score=2, mismatch_score=-1, open_gap_score=-7, extend_gap_score=-0.5),
        dict(
            substitution_matrix=substitution_matrices.load("BLOSUM62"),
            open_gap_score=-11,
            extend_gap_score=-1,
        ),
    )
    agreement = set()
    first = True
    for options in settings:
        aligner = PairwiseAligner(mode="global", **options)
        results = aligner.align(query, homolog)
        require(0 < len(results) <= 32, "Mature homolog alignment is too ambiguous")
        for result in results:
            pairs = {
                (query_i, ref_i)
                for a, b in zip(*result.aligned, strict=True)
                for query_i, ref_i in zip(range(*a), range(*b), strict=True)
            }
            agreement = pairs if first else agreement & pairs
            first = False
    return agreement


def reference_rows(parent, variants, homologs):
    alignments = {}
    for name, homolog in homologs.items():
        pairs = concordant_maps(parent, homolog)
        for sequence in variants.values():
            pairs &= concordant_maps(sequence, homolog)
        require(
            pairs and sum(parent[i] == homolog[j] for i, j in pairs) / len(pairs) >= 0.60,
            f"{name}: direct mature alignment differs from reviewed homolog",
        )
        row = ["-"] * len(parent)
        for i, j in pairs:
            row[i] = homolog[j]
        alignments[name] = ("".join(row), sorted((i + 1, j + 1) for i, j in pairs))
    return alignments


def write_a3m(directory, name, query, target, homologs):
    rows = [(name, query)]
    used = {query}
    for title, row in homologs:
        if row not in used:
            rows.append((title, row))
            used.add(row)
    require(all(len(row) == len(query) for _, row in rows), "Mature query axes differ")
    path = directory / f"{name}.a3m"
    path.write_text("".join(f">{title}\n{row}\n" for title, row in rows), encoding="ascii")
    coverage = [sum(row[i] != "-" for _, row in rows[1:]) for i in range(len(query))]
    pos = target["published_site_1based"]
    return {
        **target,
        "a3m": path.name,
        "a3m_sha256": digest(path),
        "rows": len(rows),
        "homolog_covered_residues": sum(bool(n) for n in coverage),
        "homolog_support_per_query_residue": coverage,
        "homolog_rows_at_published_site": coverage[pos - 1],
        "neff_identity_80pct": identity_neff([row for _, row in rows], 0.7 * len(query)),
    }


def run(root, output):
    frozen, parents, chains, tasks = check_sources(root, output)
    profile, reviewed, pin = approved_profile(root / "structure-pilot-audit/s8-msa")
    homologs, references = archive_sequences(output / "public-reference")
    base = {
        "frozen_snapshot_manifest_sha256": frozen["snapshot_manifest_sha256"],
        "pfam_accession": PFAM,
        "source_url": SOURCE + "?annotation=alignment:seed",
        "seed_sha256": pin["seed_sha256"],
        "profile_sha256": pin["profile_sha256"],
        "source_publication": f"https://doi.org/{DOI}",
        "scope": "published mature industrial detergent-enzyme constructs",
        "reviewed_pfam_seed_accessions": SEED_REFERENCES,
    }
    comparison = {"pfam-only": {}, "mature-augmented": {}}
    maps = {}
    for group, parent in parents.items():
        variants = {name: seq for name, seq in chains.items() if TARGETS[name][2] == group}
        seeds = seeds_on_shared_axis(profile, reviewed, parent, variants)
        natural = reference_rows(parent, variants, homologs)
        maps[group] = {name: mapping for name, (_, mapping) in natural.items()}
        for experiment, rows in (
            ("pfam-only", seeds),
            ("mature-augmented", [*seeds, *((pdb, seq) for pdb, (seq, _) in natural.items())]),
        ):
            directory = output / experiment
            directory.mkdir(parents=True, exist_ok=True)
            for name, query in variants.items():
                task = write_a3m(directory, name, query, tasks[name], rows)
                comparison[experiment][name] = task
                print(
                    experiment,
                    name,
                    task["rows"],
                    task["homolog_covered_residues"],
                    task["homolog_rows_at_published_site"],
                )
    map_path = output / "public_mature_homolog_crosswalk.json"
    write_json(map_path, {"references": references, "coordinate_maps_1based": maps})
    for experiment, summary in comparison.items():
        manifest = {
            **base,
            "alignment_scope": experiment,
            "mature_homolog_crosswalk_sha256": digest(map_path)
            if experiment == "mature-augmented"
            else None,
            "tasks": summary,
        }
        write_json(output / experiment / "input_manifest.json", manifest)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("training_root", type=Path)
    cli.add_argument("output", type=Path)
    args = cli.parse_args()
    run(args.training_root, args.output)
