"""Attach reported reference chains to existing FDA and Affitin observations."""

from hashlib import sha256

from build_bridge_increment import FDA, FDA_LOTS, FDA_REPORT, FDA_RESULTS
from build_report_affitin_review import ARTICLE_URL, MANUSCRIPT_SHA256, PANELS, SOURCE_ID

INFLIXIMAB_SEQUENCE_SOURCE = (
    "https://www.accessdata.fda.gov/drugsatfda_docs/nda/2016/125544Orig1s000PharmR.pdf"
)
INFLIXIMAB_SEQUENCE_SOURCE_SHA256 = (
    "7b87a9b395c286e9bd9a0f122616089b1d7416eb8ae13c807d7f3d38ce4f63c4"
)

# BLA 125544 Pharmacology Review, Figure 1 (PDF pages 8 and 26). The FDA
# explicitly identifies the displayed CT-P13 chains as identical to infliximab.
INFLIXIMAB_HEAVY = (
    "EVKLEESGGGLVQPGGSMKLSCVASGFIFSNHWMNWVRQSPEKGLEWVAEIRSKSINSATHYAESVKGRFTISRD"
    "DSKSAVYLQMTDLRTEDTGVYYCSRNYYGSTYDYWGQGTTLTVSSASTKGPSVFPLAPSSKSTSGGTAALGCLVK"
    "DYFPEPVTVSWNSGALTSGVHTFPAVLQSSGLYSLSSVVTVPSSSLGTQTYICNVNHKPSNTKVDKKVEPKSCDK"
    "THTCPPCPAPELLGGPSVFLFPPKPKDTLMISRTPEVTCVVVDVSHEDPEVKFNWYVDGVEVHNAKTKPREEQYN"
    "STYRVVSVLTVLHQDWLNGKEYKCKVSNKALPAPIEKTISKAKGQPREPQVYTLPPSRDELTKNQVSLTCLVKGF"
    "YPSDIAVEWESNGQPENNYKTTPPVLDSDGSFFLYSKLTVDKSRWQQGNVFSCSVMHEALHNHYTQKSLSLSPGK"
)
INFLIXIMAB_LIGHT = (
    "DILLTQSPAILSVSPGERVSFSCRASQFVGSSIHWYQQRTNGSPRLLIKYASESMSGIPSRFSGSGSGTDFTLSI"
    "NTVESEDIADYYCQQSHSWPFTFGSGTNLEVKRTVAAPSVFIFPPSDEQLKSGTASVVCLLNNFYPREAKVQWKV"
    "DNALQSGNSQESVTEQDSKDSTYSLSSTLTLSKADYEKHKVYACEVTHQGLSSPVTKSFNRGEC"
)

# Published insert cores from the sequenced constructs in author manuscript
# Methods 2.1 and Figure 1D. The cloning sites and vector-derived tag are outside
# the insert references.
AFFITIN_CORES = {
    "D1Sso7d": "ATVKFKYKGEEKEVDISKIKKVWRDRLAAVFTYDEGGGKTGYGWVFTKDAPKELLQMLEKQK",
    "D1Sso7d-DM": "ATVKFKYKGEELEVDISKIKKVWRDRLAAVFTYDLGGGKTGYGWVFTKDAPKELLQMLEKQK",
}

FDA_CASES = {
    f"inflx:{market}:{task}": (material, lot, task)
    for index, (material, lot, market) in enumerate(FDA_LOTS)
    for _, task, _, _, values in FDA_RESULTS
    if values[index] is not None
}
FDA_CASES.update(
    {
        f"inflx:{market}:deamidation:{peptide}": (
            material,
            lot,
            "igg_peptide_deamidation_direction",
        )
        for material, lot, market in FDA_LOTS
        for peptide in ("H7", "H16", "H38")
    }
)
AFFITIN_CASES = {
    f"affitin-2014-{construct.lower()}-ph{ph}-figure-final": (construct, panel, ph)
    for panel, construct, *_ in PANELS
    for ph in (11, 12, 13)
}


def reference_chain(sequence, role, copies, url, locator, source_file_sha256, scope):
    return {
        "sequence": sequence,
        "chain_role": role,
        "copy_number": copies,
        "source_url": url,
        "source_locator": locator,
        "source_file_sha256": source_file_sha256,
        "reference_sequence_sha256": sha256(sequence.encode("ascii")).hexdigest(),
        "reference_residue_count": len(sequence),
        "sequence_scope": scope,
    }


def attach_infliximab(row, case):
    material, lot, task = case
    metadata = row["construct_metadata"]
    if (
        row["study_id"] != FDA
        or row["source_url"] != FDA_REPORT
        or row["construct_name"] != material
        or row["task_id"] != task
        or metadata.get("reported_lot") != lot
        or row.get("batch_id") != f"{FDA}:{lot}"
        or row["exposure"].get("ph") != 8
        or row["exposure"].get("duration_h") != 336
    ):
        raise ValueError(f"FDA reference lookup mismatch for {row['local_id']}")
    chains = [
        reference_chain(
            sequence,
            role,
            2,
            INFLIXIMAB_SEQUENCE_SOURCE,
            f"BLA 125544 Pharmacology Review, Figure 1, {chain_name} chain",
            INFLIXIMAB_SEQUENCE_SOURCE_SHA256,
            "mature_canonical_infliximab_reference",
        )
        for sequence, role, chain_name in (
            (INFLIXIMAB_HEAVY, "heavy_chain", "heavy"),
            (INFLIXIMAB_LIGHT, "kappa_light_chain", "light"),
        )
    ]
    return {
        **row,
        "sequence_status": "reference_only",
        "chains": chains,
        "construct_metadata": {
            **metadata,
            "reference_scope": "Canonical 450-aa heavy and 214-aa light chains, two copies each.",
            "assay_material_sequence_evidence": (
                "BLA 761072 Chemistry Review §3.2.R.3.2.3.1 reports identical variable and "
                "constant amino acid sequences across PF-06438179, US and EU Remicade by "
                "peptide mapping and Edman sequencing. The lot identifiers are those in "
                "the original stress panel in §3.2.R.3.3.3."
            ),
            "assayed_proteoform_limit": (
                "C-terminal lysine retention, glycoforms and stress products vary. "
                "The reference does not identify a single assayed lot proteoform."
            ),
        },
    }


def attach_affitin(row, case):
    construct, panel, ph = case
    if (
        row["study_id"] != SOURCE_ID
        or row["source_url"] != ARTICLE_URL
        or row["construct_name"] != construct
        or row["task_id"] != "spr_percent_active_after_alkali_denominator_unresolved"
        or row["measurement"].get("source_figure_pdf_sha256") != MANUSCRIPT_SHA256
        or row.get("batch_id") != f"affitin_2014_figure_{panel.lower()}"
        or row["exposure"].get("ph") != ph
    ):
        raise ValueError(f"Affitin reference lookup mismatch for {row['local_id']}")
    chain = reference_chain(
        AFFITIN_CORES[construct],
        "affitin_insert_core",
        None,
        ARTICLE_URL,
        "Sequenced insert in author manuscript Methods §2.1 and alignment Figure 1D",
        MANUSCRIPT_SHA256,
        "published_insert_core_excluding_restriction_sites_and_tag",
    )
    return {
        **row,
        "sequence_status": "reference_only",
        "chains": [chain],
        "construct_metadata": {
            **row["construct_metadata"],
            "reference_scope": "62-aa published insert core only.",
            "assayed_proteoform_limit": (
                "The RGS-His6 tag is reported. Vector junction, soluble protein termini "
                "and exact terminal processing remain unconfirmed."
            ),
        },
    }


def attach_report_affinity_references(row: dict) -> dict:
    """Supply reference chains for the reviewed source and observation pairs."""
    if row["sequence_status"] != "unknown" or row["chains"]:
        return row
    local_id = row["local_id"]
    if row["source_id"] == FDA and local_id in FDA_CASES:
        return attach_infliximab(row, FDA_CASES[local_id])
    if row["source_id"] == SOURCE_ID and local_id in AFFITIN_CASES:
        return attach_affitin(row, AFFITIN_CASES[local_id])
    return row
