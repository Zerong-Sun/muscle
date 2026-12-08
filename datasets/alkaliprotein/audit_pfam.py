"""Scan a targeted local set of Pfam profiles for domain overlap across evidence groups."""

from collections import defaultdict
from hashlib import file_digest
from itertools import combinations

# Profile input files are the official InterPro downloads for these accessions.
PFAM_ACCESSIONS = (
    "PF00047", "PF00049", "PF00079", "PF00128", "PF00150", "PF00314",
    "PF00331", "PF00457", "PF00515", "PF00704", "PF01341", "PF01546",
    "PF02156", "PF07686", "PF07719", "PF07720", "PF07721",
)
PFAM_URL = "https://www.ebi.ac.uk/interpro/wwwapi/entry/pfam/{}/?annotation=hmm"
HIT_COLUMNS = (
    "chain_sha256", "evidence_group", "profile", "profile_version", "description",
    "sequence_start_1based", "sequence_end_1based", "profile_start_1based", "profile_end_1based",
    "domain_bitscore",
)
LINK_COLUMNS = ("profile", "left_group", "right_group")


def as_text(field):
    return field.decode() if isinstance(field, bytes) else field


def pfam_overlap(chains, groups_by_construct, model_dir, workers):
    import pyhmmer
    from pyhmmer import easel, hmmer, plan7

    protein = easel.Alphabet.amino()
    by_hash = {
        row["sequence_sha256"]: (row["sequence"], groups_by_construct[row["construct_id"]])
        for row in chains
    }
    sequences = easel.DigitalSequenceBlock(protein)
    for digest, (sequence, _) in sorted(by_hash.items()):
        text_sequence = easel.TextSequence(name=digest.encode(), sequence=sequence)
        sequences.append(text_sequence.digitize(protein))
    models = []
    input_files = []
    for accession in PFAM_ACCESSIONS:
        path = model_dir / f"{accession}.hmm"
        with plan7.HMMFile(path) as handle:
            profiles = list(handle)
        if len(profiles) != 1:
            raise ValueError(f"Expected one official Pfam profile in {path}")
        model = profiles[0]
        versioned = as_text(model.accession)
        if not versioned or versioned.split(".", 1)[0] != accession or not model.cutoffs.gathering_available():
            raise ValueError(f"Invalid Pfam accession or missing gathering thresholds in {path}")
        models.append(model)
        with path.open("rb") as handle:
            digest = file_digest(handle, "sha256").hexdigest()
        input_files.append({
            "accession": accession,
            "accession_and_version": versioned,
            "name": as_text(model.name),
            "sha256": digest,
            "source": PFAM_URL.format(accession),
        })
    matches = []
    groups_by_profile = defaultdict(set)
    for model, result in zip(models, hmmer.hmmsearch(
            models, sequences, bit_cutoffs="gathering", cpus=workers), strict=True):
        versioned = as_text(model.accession)
        profile = versioned.split(".", 1)[0]
        for hit in result.included:
            chain_hash = as_text(hit.name)
            group = by_hash[chain_hash][1]
            for domain in hit.domains.included:
                aln = domain.alignment
                matches.append(dict(zip(HIT_COLUMNS, (
                    chain_hash, group, profile, versioned, as_text(model.name),
                    aln.target_from, aln.target_to, aln.hmm_from, aln.hmm_to, round(domain.score, 5),
                ), strict=True)))
                groups_by_profile[profile].add(group)
    links = [
        dict(zip(LINK_COLUMNS, (profile, left, right), strict=True))
        for profile, groups in sorted(groups_by_profile.items())
        for left, right in combinations(sorted(groups), 2)
    ]
    info = {
        "scope": "Targeted Pfam models, not an exhaustive domain scan",
        "method": "PyHMMER hmmsearch with each profile's sequence and domain gathering cutoffs",
        "pyhmmer_version": pyhmmer.__version__,
        "models": input_files,
        "chains_with_hit": len({row["chain_sha256"] for row in matches}),
        "accepted_hits": len(matches),
        "cross_group_domain_links": len(links),
    }
    return sorted(matches, key=lambda row: (
        row["chain_sha256"], row["profile"], row["sequence_start_1based"], row["sequence_end_1based"],
    )), links, info
