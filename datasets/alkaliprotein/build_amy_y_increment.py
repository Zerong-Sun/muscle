"""Retrospective aqueous alkaline-residual observations for industrial AmyY."""

from hashlib import sha256
from pathlib import Path
from typing import Iterator

from build_enzymes import CC_BY, _chain, _rights, _row
from build_enzymes_increment import _digitized


INPUT = Path("datasets/alkaliprotein/build_amy_y_increment.py")
DOI = "10.1128/aem.00660-26"
ARTICLE = "https://pmc.ncbi.nlm.nih.gov/articles/PMC13599479/"
FIGURE = "https://cdn.ncbi.nlm.nih.gov/pmc/blobs/aecc/13599479/7b7fddb3ae36/aem.00660-26.f003.webp"
FIGURE_SHA256 = "2fba3cea62634c6b16a1aaa7e12b4f11c777264b79e16b635ad3d56abb6b1379"
PRECURSOR = "https://www.ncbi.nlm.nih.gov/protein/MEN3159421.1"
PRECURSOR_SHA256 = "990c69334008c2700df713965c0ee0410dd0e8fa572a2eb91566b503f436f3f8"
MATURE_CORE_SHA256 = "7204df1ac4d59c0205c78e6dd7392419b5be0ce136565b34b28ab8dd8296963d"

# Natural mature core, including CBM20. The cytosolic construct's
# actual initiator residue and C-terminal linker and tag were not deposited.
MATURE_CORE = (
    "SELPQIPPQQVNNTMYQAFYWDAYPGLWANLPAMAAPLAERGITSMWLPPAAKGMNGTFSVGYDVYDLWDLGEFNQ"
    "KGTTATRYGTRQQLQQALSALDQLGIQAYFDVVFNHRMGADAQEHIPGFGLAWTEYHLQGRQAHYTQQNWGYLWHD"
    "FDWNWTAFNGSDNQLYPGKWWGNTFHFPYLMGEDVDYNRFEVQQEMKAWGEWIINSVGFSGFRMDAIAHVDTDFTR"
    "DWINHVQWATSEDVFFVAEAWVSDINGYLDAVNTPHLRAFDFNLREDFVALSSGSKDMRWWGGLVNSQHRDRAVTF"
    "VDNHDTSRAGNPYGMPQVINYKNQAYAYILLREHGVPTVFARDYDEFGMAPTLDKLIEARRYFAYGPGHEYSGNTE"
    "AVYAYVREGLSTVPGTGLVMLISGRNWGGQQSFTINSHQPNTTFYDYTGNVSGTVTTNAQGYGSFPVTMTESTGWS"
    "VWVPQSNGGTQPGSITLRMTKDVGYGFSLFFTGSSAELTNWGGGIEGTWTSGHVWEVTIPDPGNFEWKTRKGPTGG"
    "SGQNWESGSNHNQSNLHPSFHGGF"
)


def iter_amy_y_increment(root: Path) -> Iterator[dict]:
    """Yield the Figure 3D alkaline stability arm using its separate red axis."""
    digest = sha256(MATURE_CORE.encode("ascii")).hexdigest()
    if len(MATURE_CORE) != 556 or digest != MATURE_CORE_SHA256:
        raise ValueError("AmyY mature reference sequence integrity check failed")
    reference = _chain(
        MATURE_CORE, "reference_core", copy_number=1,
        reference_accession="MEN3159421.1", reference_residues="32–587",
        sequence_locator=PRECURSOR, precursor_sequence_sha256=PRECURSOR_SHA256,
        sequence_terms="https://www.ncbi.nlm.nih.gov/genbank/about/",
        sequence_provenance="Natural core after the published native 31-residue signal-peptide deletion",
    )
    # Marker centers in the 1600×1289 publication image. The half-pH
    # tick at 7.5 has no observation, and catalytic-series markers are omitted.
    readings = (
        (8, 1096, 549), (8.5, 1124, 550), (9, 1152, 544), (9.5, 1180, 559),
        (10, 1208, 550), (10.5, 1236, 544), (11, 1264, 657),
        (11.5, 1292, 758), (12, 1320, 758),
    )
    for ph, x, y in readings:
        measurement = {
            **_digitized(x, y, 758, 520, 2, FIGURE, FIGURE_SHA256),
            "denominator": None, "assay_replicates_reported": 3,
            "source_axis": "Figure 3D right red axis, residual activity (%)",
            "source_author_range_summary": (
                "More than 80% activity retained across pH 8.0–10.5 after this challenge"
                if ph <= 10.5 else None
            ),
        }
        yield _row(
            DOI, ARTICLE, f"Figure 3D, red stability series, pH {ph}; Biochemical Characterization methods",
            DOI, "GH13", f"amyy-wt-figure3d-ph{ph}", "enzyme_relative_activity_denominator_unresolved",
            INPUT, domain="enzyme", evidence_role="candidate", label_kind="interval", unit="percent",
            construct_name="AmyY full-length WT recombinant", parent_id="amyy_alkalimonas_nch2",
            batch_id="amyy_figure3d_wt", sequence_status="reference_only", chains=[reference],
            candidate_status="assayed_terminal_sequence_and_normalization_pending",
            measurement=measurement,
            exposure={
                "ph": ph, "temperature_c": 40, "duration_h": 3,
                "buffer": "50 mM Britton–Robinson", "challenge_type": "buffered_ph_preincubation",
            },
            readout={
                "assay": "DNS reducing-end activity", "assay_wavelength_nm": 550,
                "ph": 10, "temperature_c": 50, "duration_min": 10, "buffer": "50 mM glycine–NaOH",
                "substrate": "soluble potato starch",
            },
            construct_metadata={
                "organism": "Alkalimonas sp. NCh-2", "sample_origin": "alkaline hot spring",
                "natural_reference_accession": "MEN3159421.1",
                "source_structures": [
                    "https://www.rcsb.org/structure/24ZP",
                    "https://www.rcsb.org/structure/24ZQ",
                ],
                "structure_sequence_crosswalk": (
                    "Both deposited polymer sequences equal precursor residues 1–500 and omit residues 501–587. "
                    "The apo coordinates model native residues 32–493. "
                    "The assayed WT contains CBM20 and has a reported C-terminal His tag; exact assayed termini are unresolved."
                ),
            },
            notes=(
                "Figure and methods do not name the reference denominator for this panel. "
                "Graph-reading uncertainty is independent of the plotted replicate standard deviations. "
                "Baseline-height signals do not establish analytical detection limits."
            ),
            **_rights(CC_BY),
        )
