"""Prepare full-chain, seed-projected MSAs for the reviewed AmyK38 assay pair."""

import argparse
import json
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory

import pyhmmer
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from Bio.SeqUtils import seq1
from build_dataset import digest
from mac_training_af2_pilot import checked_alignments, read_csv
from mac_training_af2_public_msa import ALPHABET, identity_neff, project_query
from pyhmmer import easel, hmmer, plan7
from verify_dataset import require

PFAM = "PF00128.32"
SEED_SHA = "66935eb989a01a718c3d41e8efcecf33c59dae09365c8a9d8cd29b8f1bfced65"
PROFILE_SHA = "d1504b5c545dee4ba4090d4b2f506135daf972c3fc2d526638f39c7f5ea26267"
CIF_SHA = "638f0daf18dcd526941e3119f707a2d139ba7ff0a87b6c613a1286f9fbed7ad5"
STUDY = "10.5458/jag.54.77"
TASKS = {
    "AmyK38_WT": "ct-2330ebf7596adc9ac07130e4",
    "AmyK38_R168P": "ct-58b864b41935c6e6cc8afb7e",
}
RANK25_TASKS = {
    "AmyK38_WT": TASKS["AmyK38_WT"],
    "AmyK38_Y169P": "ct-6daf6af86a6debf9105cb963",
}
SEED_ALLOWLIST = {
    "Q65MW2_BACLD": ("Q65MW2", "Bacillus licheniformis carbohydrate hydrolase"),
    "IMA5_YEAST": ("P40884", "Saccharomyces cerevisiae oligo-1,6-glucosidase"),
    "MAL32_YEAST": ("P38158", "Saccharomyces cerevisiae alpha-glucosidase"),
    "MALX4_YEAST": ("P0CW41", "Saccharomyces cerevisiae oligo-1,6-glucosidase"),
    "TREC_BACSU": ("P39795", "Bacillus subtilis trehalose-6-phosphate hydrolase"),
    "Q9KZ11_STRCO": ("Q9KZ11", "Streptomyces coelicolor GH13 seed domain"),
    "AMYA3_ASPOR": ("P0C1B4", "Aspergillus oryzae Taka-amylase seed domain"),
    "Q5L242_GEOKA": ("Q5L242", "Geobacillus kaustophilus GH13 seed domain"),
    "Q8R907_CALS4": ("Q8R907", "Caldanaerobacter subterraneus GH13 seed domain"),
}


def checked_views(root, tasks):
    views = root / "views"
    manifest_path = views / "views_manifest.json"
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    for table in ("observations.csv", "constructs.csv", "pfam_hits.csv"):
        require(
            digest(views / table) == manifest["tables"][table]["sha256"], f"Frozen {table} changed"
        )
    eligible = {
        (row["construct_id"], row["study_id"], row["family_id"])
        for row in read_csv(views / "observations.csv")
        if row["model_eligible"] == "true"
    }
    constructs = {row["construct_id"]: row for row in read_csv(views / "constructs.csv")}
    pfam_hits = read_csv(views / "pfam_hits.csv")
    chains, profile_hits = {}, {}
    for name, construct_id in tasks.items():
        require(
            (construct_id, STUDY, "GH13") in eligible, f"{name}: outside the frozen GH13 cohort"
        )
        row = constructs[construct_id]
        (chain,) = json.loads(row["chains_json"])
        sequence = chain["sequence"]
        require(
            len(sequence) == 480 and set(sequence) <= ALPHABET, f"{name}: expected complete chain"
        )
        require(
            sha256(sequence.encode("ascii")).hexdigest() == chain["sequence_sha256"],
            f"{name}: chain hash differs",
        )
        chains[name] = chain
        (hit,) = [
            hit
            for hit in pfam_hits
            if hit["chain_sha256"] == chain["sequence_sha256"] and hit["profile_version"] == PFAM
        ]
        profile_hits[name] = hit
    return chains, profile_hits, manifest, manifest_path


def checked_parent(root, chains, variant_name, substitution):
    parent = chains["AmyK38_WT"]["sequence"]
    variant = chains[variant_name]["sequence"]
    changes = [
        (i, a, b) for i, (a, b) in enumerate(zip(parent, variant, strict=True), start=1) if a != b
    ]
    require(changes == [substitution], "Published parent differs outside the named substitution")
    mmcif = root / "structure/mmcif/1UD2.cif"
    require(digest(mmcif) == CIF_SHA, "1UD2 public coordinate file changed")
    data = MMCIF2Dict(str(mmcif))
    scheme = "_pdbx_poly_seq_scheme."
    chain_a = [
        (int(residue_id), seq1(code))
        for label, residue_id, code in zip(
            data[scheme + "asym_id"],
            data[scheme + "seq_id"],
            data[scheme + "mon_id"],
            strict=True,
        )
        if label == "A"
    ]
    require(
        [position for position, _ in chain_a] == list(range(1, 481))
        and "".join(residue for _, residue in chain_a) == parent,
        "1UD2 polymer chain A differs from exact frozen WT chain",
    )
    return {
        "pdb_id": "1UD2",
        "label_asym_id": "A",
        "reference_role": "independent experimental comparator for the exact WT chain",
        "used_as_template": False,
        "sequence_sha256": chains["AmyK38_WT"]["sequence_sha256"],
        "coordinates_sha256": CIF_SHA,
        "source_url": "https://www.rcsb.org/structure/1UD2",
        "variant_relative_to_parent": variant_name.removeprefix("AmyK38_"),
    }


def profile_and_seed(seed_path, profile_path):
    require(
        digest(seed_path) == SEED_SHA and digest(profile_path) == PROFILE_SHA, "Pfam inputs changed"
    )
    with plan7.HMMFile(profile_path) as stream:
        profile = stream.read()
    with easel.MSAFile(seed_path, format="stockholm") as stream:
        seed = stream.read()
    require(
        profile.accession == seed.accession == PFAM, "Pfam version differs between seed and HMM"
    )
    allowed = {}
    for name, aligned in zip(seed.names, seed.alignment, strict=True):
        short = name.split("/")[0]
        if short in SEED_ALLOWLIST:
            sequence = "".join(symbol for symbol in aligned.upper() if symbol.isalpha())
            require(set(sequence) <= ALPHABET, f"Unsupported residue in vetted seed {short}")
            allowed[name] = sequence
    require(len(allowed) == len(SEED_ALLOWLIST), "Missing expected vetted GH13 seed references")
    return profile, len(seed.sequences), allowed


def build_homologs(chains, profile_hits, profile, seed_sequences):
    queries = {name: row["sequence"] for name, row in chains.items()}
    aligned = hmmer.hmmalign(
        profile,
        [
            easel.TextSequence(name=name.encode("ascii"), sequence=sequence).digitize(
                profile.alphabet
            )
            for name, sequence in {**queries, **seed_sequences}.items()
        ],
        trim=False,
        all_consensus_cols=True,
    )
    rf = aligned.reference
    require(rf.count("x") == profile.M, "HMM alignment lost profile-state columns")
    by_name = dict(zip(aligned.names, aligned.alignment, strict=True))
    mappings = [project_query(seq, rf, by_name[name]) for name, seq in queries.items()]
    low = max(int(hit["sequence_start_1based"]) for hit in profile_hits.values()) - 1
    high = min(int(hit["sequence_end_1based"]) for hit in profile_hits.values())
    positions = [
        a if a is not None and a == b and low <= a < high else None
        for a, b in zip(*mappings, strict=True)
    ]
    shared = sum(position is not None for position in positions)
    require(shared > 0, "No shared profile columns within the frozen domain")
    seen = {row["sequence"] for row in chains.values()}
    rows, review = [], []
    for name in seed_sequences:
        sequence = ["-"] * 480
        match_symbols = [
            symbol.upper() for state, symbol in zip(rf, by_name[name], strict=True) if state == "x"
        ]
        for position, aa in zip(positions, match_symbols, strict=True):
            if position is not None and aa in ALPHABET:
                sequence[position] = aa
        projected = "".join(sequence)
        covered = 480 - projected.count("-")
        accepted = covered >= 0.75 * shared and projected not in seen
        if accepted:
            rows.append((name, projected))
            seen.add(projected)
        accession, context = SEED_ALLOWLIST[name.split("/")[0]]
        review.append(
            {
                "seed_id": name,
                "uniprot_accession": accession,
                "source_url": f"https://www.uniprot.org/uniprotkb/{accession}/entry",
                "research_context": context,
                "projected_residues": covered,
                "retained": accepted,
            }
        )
    require(len(rows) >= 2, "Too few vetted GH13 homologs after projection")
    return rows, review, positions, shared, [low + 1, high]


def missing_intervals(support):
    intervals = []
    for pos, count in enumerate(support, start=1):
        if count == 0:
            if intervals and intervals[-1][1] == pos - 1:
                intervals[-1][1] = pos
            else:
                intervals.append([pos, pos])
    return intervals


def run(root, profile_path, rank):
    tasks, variant, substitution = (
        (TASKS, "AmyK38_R168P", (168, "R", "P"))
        if rank == 16
        else (RANK25_TASKS, "AmyK38_Y169P", (169, "Y", "P"))
    )
    chains, hits, frozen, views_manifest = checked_views(root, tasks)
    parent = checked_parent(root, chains, variant, substitution)
    audit = root / "structure-pilot-audit"
    seed_path = audit / "public-seeds/PF00128.32.seed.sto"
    profile, seed_depth, seeds = profile_and_seed(seed_path, profile_path)
    homologs, review, positions, shared, bounds = build_homologs(chains, hits, profile, seeds)
    support = [sum(row[i] != "-" for _, row in homologs) for i in range(480)]
    scheme = "Shared HMM match coordinates inside frozen GH13 catalytic-domain envelope"
    status = {
        "source_url": "https://www.ebi.ac.uk/interpro/api/entry/pfam/PF00128/?annotation=alignment:seed",
        "study_url": f"https://doi.org/{STUDY}",
        "frozen_snapshot_manifest_sha256": frozen["snapshot_manifest_sha256"],
        "views_manifest_sha256": digest(views_manifest),
        "pfam_accession": PFAM,
        "seed_sha256": SEED_SHA,
        "profile_sha256": PROFILE_SHA,
        "pyhmmer_version": pyhmmer.__version__,
        "source_seed_rows": seed_depth,
        "reviewed_seed_rows": len(seeds),
        "nonallowlisted_source_rows": seed_depth - len(seeds),
        "public_seed_review": review,
        "parent_reference": parent,
        "projection": scheme,
        "frozen_shared_envelope_1based_inclusive": bounds,
        "shared_mapped_query_residues": shared,
        "profile_state_to_query_residue_1based": [
            pos + 1 if pos is not None else None for pos in positions
        ],
        "pilot_scope": f"rank {rank} assay variant and WT comparator from the same assay study",
        "not_prepared": {
            "pilot_ranks": [3, 11, 20, 23],
            "scope": "Amy707 patent constructs",
            "reason": "Separate lineage with patent-listed chains and catalytic-domain hits.",
            "exact_parent_structure_status": "pending_reference_audit",
            "source_url": "https://patents.google.com/patent/US20210189363A1/en",
        },
        "inference": "not_run",
        "tasks": {},
    }
    out = audit / "gh13-msa" if rank == 16 else audit / "gh13-rank25-msa"
    output_chains = chains if rank == 16 else {variant: chains[variant]}
    if rank == 25:
        earlier = audit / "gh13-msa/input_manifest.json"
        source = json.loads(earlier.read_text(encoding="utf-8"))
        require(
            source["views_manifest_sha256"] == status["views_manifest_sha256"],
            "Rank 16 and rank 25 must use the same frozen views",
        )
        previous = source["tasks"]["AmyK38_R168P"]
        previous_alignment = earlier.parent / previous["a3m"]
        require(digest(previous_alignment) == previous["a3m_sha256"], "Rank 16 A3M hash differs")
        previous_homologs = previous_alignment.read_text(encoding="ascii").splitlines()[2:]
        require(
            previous_homologs[::2] == [f">{key}" for key, _ in homologs],
            "Rank 25 seed panel differs from rank 16",
        )
        previous_support = previous["homolog_support_per_query_residue"]
        differing_sites = [
            index
            for index, (old, new) in enumerate(zip(previous_support, support, strict=True), 1)
            if old != new
        ]
        status["rank16_comparison"] = {
            "manifest_sha256": digest(earlier),
            "identical_seed_panel": True,
            "homolog_cell_differences": sum(
                a != b
                for old, (_, new) in zip(previous_homologs[1::2], homologs, strict=True)
                for a, b in zip(old, new, strict=True)
            ),
            "changed_support_sites_1based": differing_sites,
            "rank16_site_168_support": previous_support[167],
            "rank25_site_169_support": support[168],
        }
    with TemporaryDirectory(dir=audit) as path:
        stage = Path(path)
        for name, chain in output_chains.items():
            a3m = stage / f"{name}.a3m"
            rows = [(name, chain["sequence"]), *homologs]
            a3m.write_text("".join(f">{key}\n{seq}\n" for key, seq in rows), encoding="ascii")
            status["tasks"][name] = {
                "construct_id": tasks[name],
                "pilot_rank": rank if name == variant else None,
                "sequence_sha256": chain["sequence_sha256"],
                "a3m": a3m.name,
                "a3m_sha256": digest(a3m),
                "rows": len(rows),
                "query_residues": len(chain["sequence"]),
                "full_query_retained": True,
                "homolog_covered_residues": sum(count > 0 for count in support),
                "homolog_support_per_query_residue": support,
                "unsupported_intervals_1based_inclusive": missing_intervals(support),
                "seed_ids": [key for key, _ in homologs],
                "neff_identity_80pct": identity_neff(
                    [seq for _, seq in rows], min_joint=0.7 * shared
                ),
            }
        manifest = stage / "input_manifest.json"
        manifest.write_text(json.dumps(status, indent=2) + "\n", encoding="utf-8")
        checked_alignments(manifest, output_chains, frozen["snapshot_manifest_sha256"])
        out.mkdir(parents=True, exist_ok=True)
        for record in status["tasks"].values():
            (stage / record["a3m"]).replace(out / record["a3m"])
        manifest.replace(out / manifest.name)
    covered = sum(v > 0 for v in support)
    print(f"AmyK38 pair: {1 + len(homologs)} rows per A3M, {covered}/480 supported")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("training_root", type=Path)
    parser.add_argument("profile", type=Path)
    parser.add_argument("--rank", type=int, choices=(16, 25), default=16)
    args = parser.parse_args()
    run(args.training_root, args.profile, args.rank)
