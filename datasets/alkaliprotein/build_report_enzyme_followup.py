"""Qualify the ManB and CtCel6A evidence crosswalks in the expansion report."""

from collections.abc import Iterator
from hashlib import sha256
from pathlib import Path

from build_enzymes import _chain, _row
from build_enzymes_increment import _manb


MANB_ASSAY = "10.1186/1475-2859-9-20"
MANB_PREPARATION = "10.1107/S1744309110049067"
CORE_ACCESSION = "Q65MP4"
CORE_URL = f"https://www.uniprot.org/uniprotkb/{CORE_ACCESSION}/entry"
CORE_TERMS = "https://www.uniprot.org/help/license"
DSM13_URL = "https://webshop.dsmz.de/en/bacteria/Bacillus-licheniformis-oxid-14.html"
MANB_PREPARATION_SHA256 = "c4be888f981f779b96f5ab978b40a4fa07e9c934645aab7e2a867f952cd784ed"
CTCEL6A_ASSAY = "10.1007/s13205-022-03339-4"
CTCEL6A_DEPOSITS = {
    "FL": ("OM978548.1", "UZJ23261.1", "ee59ca19b1e3cecac262e0d311256fe0d0bb5a36215983f0357d2096c317023e"),
    "FL-L173E": ("OM978549.1", "UZJ23262.1", "24ae396844a358c74e1115644b8ae79b3b38b1ff6e119765bd8d8058bbacfaab"),
    "FL-Y200F": ("OM978550.1", "UZJ23263.1", "68e81409376427df7fac5013e515ed49bbeebc8acba0d06d443e5822b860e743"),
    "FL-L173E-Y200F": ("OM978551.1", "UZJ23264.1", "52dac4cfab2c885046ef24cd272761dcdda6c1217ff4e54f76ea4822d45ed04e"),
    "CD": ("OM978552.1", "UZJ23265.1", "ef714b957317d7c9001e1a28a0ef520f7be0670743b574efde71ea8b922b35de"),
    "CD-L173E": ("OM978553.1", "UZJ23266.1", "327290f3d342a51cac47582b670f4d82697ad54c620b86b0e486f87f9c1af70b"),
    "CD-Y200F": ("OM978554.1", "UZJ23267.1", "3dbf8fec2641b9261f54e9617906901d3d28537f31c5d4a75d5293e45c090839"),
    "CD-L173E-Y200F": ("OM978555.1", "UZJ23268.1", "927d1965e261328319b24d094d43f12bf307a60982b1dda5bbff163efae6c5dc"),
}


def _annotate_ctcel6a(row: dict) -> dict:
    construct_name = row["construct_name"]
    nucleotide, protein, digest = CTCEL6A_DEPOSITS[construct_name]
    is_cd = construct_name.startswith("CD")
    deposited = row["chains"][0]["sequence"].removesuffix("HHHHHH")
    if is_cd:
        deposited = "TAS" + deposited
    if sha256(deposited.encode("ascii")).hexdigest() != digest:
        raise ValueError(f"CtCel6A {construct_name} differs from the reviewed {protein} partial CDS translation")

    metadata = {
        "deposited_nucleotide_accession": nucleotide,
        "deposited_protein_accession": protein,
        "deposited_protein_url": f"https://www.ncbi.nlm.nih.gov/protein/{protein}",
        "deposited_protein_length": len(deposited),
        "deposited_protein_sha256": digest,
        "deposition_scope": "partial CDS; terminal His tag and secretory processing not represented",
    }
    if construct_name == "CD-L173E":
        metadata["publication_accession_typo"] = "OM97853, corrected to OM978553.1 by INSDC record identity"
    if construct_name == "CD-Y200F":
        metadata["deposition_record_name_discrepancy"] = "OM978554.1 calls the construct CD-Y208F; the "
        "translation differs from deposited CD only at parent residue 200, consistent with the paper's Y200F name."
    if not is_cd:
        return {**row, "construct_metadata": {**row["construct_metadata"], **metadata}}

    conflict = (
        "Figure 1 begins the CD core at parent residue 116, while the INSDC partial CDS has "
        "three additional N-terminal residues corresponding to parent residues 113–115. "
        "Neither source directly identifies the termini of the purified pH-stability sample."
    )
    return {
        **row,
        "construct_metadata": {**row["construct_metadata"], **metadata, "construct_crosswalk_conflict": conflict},
        "sequence_status": "reference_only",
        "evidence_role": "candidate",
        "chains": [_chain(
            deposited, "reference_core", sequence_sha256=digest, reference_accession=protein,
            sequence_locator=metadata["deposited_protein_url"],
            sequence_provenance=f"INSDC translated partial CDS, {nucleotide}; equivalent parent residues 113–476",
        )],
        "notes": f"{row['notes']} {conflict}",
    }


def annotate_report_enzyme_followup(row: dict) -> dict:
    """Record construct evidence on existing Figure 4 observations without duplicating them."""
    if row["source_id"] == CTCEL6A_ASSAY and row["local_id"].startswith("prabmark2022-ctcel6a-"):
        return _annotate_ctcel6a(row)
    if row["source_id"] != MANB_ASSAY or not row["local_id"].startswith("manb-dsm13-"):
        return row
    construct = {
        **row["construct_metadata"],
        "organism_reference": DSM13_URL,
        "construct_evidence": f"https://doi.org/{MANB_ASSAY}",
        "construct_crosswalk": {
            "status": "expression_junction_conflict",
            "assay_preparation": "2010 Methods describe an XhoI forward junction immediately before the "
            "native His at residue 25 and a BglII reverse junction.",
            "comparison_preparation": "2011 Methods report a BglII N-terminal junction on the native core "
            "beginning at residue 24 and infer retention of the added arginine from the intact mass.",
            "comparison_source": f"https://doi.org/{MANB_PREPARATION}",
            "missing_assay_evidence": "N-terminal identity or intact mass for the Figure 4 preparation, "
            "and the reference used for the relative activity denominator.",
        },
    }
    return {
        **row,
        "construct_metadata": construct,
        "readout": {
            **row["readout"], "substrate_solution_reported_percent": 0.5,
            "signal_wavelength_nm": 540, "calibration_standard": "D-mannose",
        },
        "notes": "The two incubation durations share the Figure 4 preparation. The 2011 intact mass "
        "belongs to a differently described cloning junction. The Figure 4 normalization baseline is unreported.",
    }


def iter_report_enzyme_followup(root: Path) -> Iterator[dict]:
    path = Path(__file__).resolve().relative_to(root.resolve())
    # Reuse the canonical native core, not the unresolved 2010 assay construct.
    core = next(_manb())["chains"][0]["sequence"]
    sequence = "R" + core + "HHHHHH"
    if len(sequence) != 344 or sha256(sequence.encode("ascii")).hexdigest() != MANB_PREPARATION_SHA256:
        raise ValueError("ManB core differs from the reviewed 2011 preparation reconstruction")

    source = f"https://doi.org/{MANB_PREPARATION}"
    yield _row(
        MANB_PREPARATION, source, "Abstract and Results section 3, purified ManB yield and intact mass",
        MANB_PREPARATION, "GH26", "manb-dsm13-crystallization-preparation-purified-yield",
        "enzyme_purified_expression_yield", path,
        domain="enzyme", unit="mg/L", label_kind="point", evidence_role="auxiliary",
        sequence_status="verified_reconstructed", construct_name="ManB DSM13 crystallization preparation (2011)",
        parent_id="manb_dsm13", batch_id="manb2011_large_scale_purification",
        chains=[_chain(
            sequence, "purified_enzyme", sequence_sha256=MANB_PREPARATION_SHA256,
            reference_accession=CORE_ACCESSION, reference_residues="24–360", reference_sequence_url=CORE_URL,
            sequence_terms_url=CORE_TERMS, construct_source=source,
        )],
        construct_metadata={
            "organism": "Bacillus licheniformis", "strain": "DSM 13", "organism_reference": DSM13_URL,
            "chain_validation": "Published 2011 core boundaries and terminal identities supported by intact mass. "
            "The authors infer the N-terminal cleavage position from the intact mass.",
            "comparison_2010_assay_source": f"https://doi.org/{MANB_ASSAY}",
            "same_as_2010_assay_construct": None,
            "reported_maldi_intact_mass_da": 39210, "reported_theoretical_mass_da": 39243.89,
            "reconstructed_average_mass_da": 39244.35,
        },
        exposure={"condition_role": "expression_and_purification", "host": "Escherichia coli Top10"},
        readout={"method": "reported recovered purified protein mass per culture volume"},
        measurement={
            "value": 50, "denominator": "litre of culture", "source_precision": "approximate",
            "measurement_basis": "author-reported expression and purification yield",
        },
        notes="Yield after purification of the 2011 preparation. The 2010 Figure 4 activity has its own sample linkage.",
        redistribution="reviewed",
        rights_basis="Pinpoint-cited numerical and construct facts from the 2011 paper with the UniProt-licensed "
        "native core. No original figures or article text reproduced.",
    )
