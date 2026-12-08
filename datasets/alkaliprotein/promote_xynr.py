"""Attach documented XynR expression-chain reconstructions to existing assays."""

from hashlib import sha256
from pathlib import Path

from build_enzymes import CC_BY, INITIAL, PDB_TERMS, _chain, _fasta


STUDY = "10.1038/s41598-024-57819-z"
ARTICLE = f"https://doi.org/{STUDY}"
CONSTRUCTION = "https://www.jstage.jst.go.jp/article/jbm/24/1/24_11/_article"
ORIGIN = "https://doi.org/10.1271/bbb.58.78"
WT_ARCHIVE = "https://www.rcsb.org/structure/8Y1M"
Q_ARCHIVE = "https://www.rcsb.org/structure/8XY0"
ANCHORS = Path("outputs/alkali-next/training-atlas/new-literature/xynr-deposited-chains.fasta")
WT_SHA256 = "8963ef2c71311a0a4448fb44d485c9ea07c4e7f4586bcd62265d4a7e1c4f51f7"
Q_SHA256 = "faa6b946f047ff5a7df1a5f42e8efc6f147eb545b38bb40a8f0dd0af672ce02a"
READOUTS = {
    "xynr_ph11_24h_37c_no_added_calcium:T315H": ("T315H", "H", 0),
    "xynr_ph11_24h_37c_no_added_calcium:T315N": ("T315N", "N", 9),
    "xynr_ph11_24h_37c_no_added_calcium:T315S": ("T315S", "S", 43),
}


def promote_xynr(row: dict, root: Path) -> dict:
    """Enrich only the three reviewed source records and preserve their identity."""
    if row["source_id"] != STUDY or row["local_id"] not in READOUTS:
        return row

    variant, residue, value = READOUTS[row["local_id"]]
    if (
        row["study_id"] != STUDY
        or row["construct_name"] != variant
        or row["task_id"] != "enzyme_residual_activity_after_alkali"
        or row["evidence_role"] != "candidate"
        or row["sequence_status"] != "unknown"
        or row["chains"]
        or row["label_kind"] != "point"
        or row["measurement"].get("value") != value
        or row["measurement"].get("denominator") != INITIAL
        or row.get("duplicate_of")
    ):
        raise ValueError(f"XynR {variant}: reviewed observation no longer matches the source row")

    by_hash = {sha256(sequence.encode()).hexdigest(): sequence
               for sequence in _fasta(root, ANCHORS).values()}
    wt = by_hash.get(WT_SHA256, "")
    q = by_hash.get(Q_SHA256, "")
    # Article residue 315 follows the additional N-terminal Met in the
    # deposited expression chain. The WT and Q chains verify the offset.
    index = 315
    if (
        len(wt) != 360
        or not wt.startswith("M")
        or not wt.endswith("HHHHHH")
        or wt[index] != "T"
        or q != wt[:index] + "Q" + wt[index + 1:]
    ):
        raise ValueError("XynR: deposited anchor chains no longer match the verified residue crosswalk")

    chain = _chain(
        wt[:index] + residue + wt[index + 1:],
        "assayed_enzyme",
        sequence_provenance="Published single substitution in the shared expression construct",
        sequence_locator=ARTICLE,
        expression_construct_source=CONSTRUCTION,
        wild_type_anchor=WT_ARCHIVE,
        substitution_crosswalk_anchor=Q_ARCHIVE,
        position_in_article=315,
        position_in_expression_chain=316,
        processing_evidence="WT and T315Q deposited polymer termini only",
    )
    return {
        **row,
        "chains": [chain],
        "construct_metadata": {
            **row.get("construct_metadata", {}),
            "organism": "Bacillus sp. TAR-1",
            "organism_reference": ORIGIN,
            "sequence_evidence_uncertainty": "Reconstructed expression chain. Individual polymer deposition and terminal processing evidence are unavailable.",
        },
        "sequence_status": "verified_reconstructed",
        "evidence_role": "direct",
        "measurement": {**row["measurement"], "label_origin": "author_text"},
        "terms_url": CC_BY,
        "rights_basis": (
            f"Author-reported factual values from {ARTICLE}. "
            f"Expression-chain reconstruction anchored to the CC0 PDB polymers ({PDB_TERMS})."
        ),
    }
