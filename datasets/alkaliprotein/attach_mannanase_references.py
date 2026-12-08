"""Bind the expressly listed detergent mannanase variants to mature reference chains."""

from hashlib import sha256
from pathlib import Path
import re

from build_enzymes import _chain
from verify_dataset import require


PARENT_INPUT = Path("outputs/alkaliprotein/source-inputs/EP3622064B1-seq2-mannanase-reference.fasta")
PARENT_HASH = "e33fcd6be43a818997552861596fc740c0fda9a2d72987e7c310d958238756b6"
LISTING_HASH = "1c359dfc2dd6669a806cbe447af1ee80b80ae9e7e37df6e02a6bfaf7b9439944"
LISTING = "https://data.epo.org/publication-server/rest/v1.2/patents/EP3622064NWB1/document.zip"
SOURCE = "US20210130743A1"
SOURCE_FAMILY = "WO2018206302A1"
SUBSTITUTION = re.compile(r"([ACDEFGHIKLMNPQRSTVWY])([1-9]\d*)([ACDEFGHIKLMNPQRSTVWY])")
ORIGINAL_PDF = "https://patentimages.storage.googleapis.com/09/eb/a2/97b807dfaf4f5a/WO2018206302A1.pdf"
ORIGINAL_PDF_HASH = "c2e29ba367bdbb1cc07a01531ae0abb2d4e4ff2a07c0d27577175d54a8a94e0a"
# The source fingerprints include residual activity and HIF from the same printed row.
TABLE3_CORRECTIONS = {
    "US20210130743A1-T3-0009": ("G47A G2575", "G47A G257S", 63.8, 2.7, 233),
    "US20210130743A1-T3-0043": ("G47A K1166R", "G47A K116R", 50.9, 1.8, 234),
    "US20210130743A1-T3-0054": ("T37P S2410", "T37P S241C", 43.6, 1.4, 235),
}


def listed_reference(parent, label):
    substitutions = {}
    for token in label.split():
        match = SUBSTITUTION.fullmatch(token)
        if not match:
            return None
        before, relative_position, after = match.groups()
        position = int(relative_position) - 1
        if position in substitutions or position >= len(parent) or before == after or parent[position] != before:
            return None
        substitutions[position] = after
    if not substitutions:
        return None
    chain = list(parent)
    for position, residue in substitutions.items():
        chain[position] = residue
    return "".join(chain)


def attach_mannanase_references(root, rows):
    fasta = (root / PARENT_INPUT).read_text(encoding="ascii").splitlines()
    require(len(fasta) > 1 and fasta[0].startswith(">EP3622064B1_SEQ_ID_NO_2_"),
            "Unexpected mannanase parent sequence identifier")
    parent = "".join(fasta[1:])
    require(len(parent) == 298 and sha256(parent.encode("ascii")).hexdigest() == PARENT_HASH,
            "Mannanase mature parent does not match the verified sequence listing")
    for row in rows:
        if row["source_id"] != SOURCE:
            yield row
            continue
        require(row["study_id"] == SOURCE_FAMILY and row["sequence_status"] == "unknown"
                and row["task_id"] == "enzyme_residual_activity_detergent_cold_control"
                and row["source_locator"].startswith(("Example 3, Table 2, ", "Example 3, Table 3, ")),
                f"{row['local_id']}: unexpected row for source-specific sequence review")
        meta = row["construct_metadata"]
        parseable = meta["source_construct_status"] == "source_label_parseable"
        label = row["construct_name"]
        if correction := TABLE3_CORRECTIONS.get(row["local_id"]):
            transcribed, verified, activity, hif, pdf_page = correction
            exposure = row["exposure"]
            measurement = row["measurement"]
            require(label == transcribed and measurement["value"] == activity
                    and measurement["source_reported_hif_separate_derived_metric"] == hif
                    and (exposure["matrix"], exposure["ph"], exposure["temperature_c"], exposure["duration_h"])
                    == ("Model O", 9, 40, 16), f"{row['local_id']}: row does not match the verified PDF correction")
            label = verified
            parseable = True
            meta = {**meta, "sequence_label_correction": {
                "transcribed_label": transcribed,
                "label_verified_in_original_pdf": label,
                "original_pdf_page": pdf_page,
                "source_url": f"{ORIGINAL_PDF}#page={pdf_page}",
                "source_sha256": ORIGINAL_PDF_HASH,
            }}
        reference = listed_reference(parent, label) if parseable else None
        if reference is None:
            gap = "patent_label_disagrees_with_mature_parent" if parseable else "ambiguous_patent_label"
            yield {**row, "construct_metadata": {**meta, "sequence_review_gap": gap}}
            continue
        yield {
            **row,
            "sequence_status": "reference_only",
            "construct_metadata": {
                **meta,
                "sequence_scope": "published_mature_variant_reference",
                "assayed_terminal_evidence": "Individual mature proteoforms were not directly confirmed in Example 3.",
            },
            "chains": [_chain(
                reference, "reported_mature_reference", copy_number=None,
                reference_accession="EP3622064B1 SEQ ID NO 2 plus the variants printed for this row",
                sequence_locator=LISTING,
                sequence_provenance="EP3622064B1 SL000001.txt, mature parent. Example 3 table label, mature numbering.",
                reference_parent_sha256=PARENT_HASH,
                sequence_listing_sha256=LISTING_HASH,
            )],
            "redistribution": "unresolved",
            "rights_basis": "Reference sequence linkage is retained in the local evidence review. Original measurement provenance is unchanged.",
        }
