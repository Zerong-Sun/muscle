"""Candidate observations for a barley polysaccharide-processing enzyme."""

from hashlib import sha256
from pathlib import Path
from typing import Iterator

from build_enzymes import _chain, _row
from build_enzymes_increment import _digitized


INPUT = Path("datasets/alkaliprotein/build_report_priority_enzyme.py")
STUDY = "10.4014/jmb.2111.11017"
ARTICLE = f"https://doi.org/{STUDY}"
ARTICLE_PDF = "https://www.jmb.or.kr/journal/download_pdf.php?doi=10.4014%2Fjmb.2111.11017"
FIGURE = "https://pdf.medrang.co.kr/JMB2/2022/032/jmb-32-4-484-f3.jpg"
FIGURE_HASH = "b41fd86704736173af7349d9315ea94f6b9d5433fffda692d3f19e8843cb5c26"
COPYRIGHT_POLICY = "https://www.jmb.or.kr/content/policy/copyright_information.html"
ARTICLE_TERMS = "https://creativecommons.org/licenses/by/4.0/"
NATURAL_REFERENCE = (
    "MPYLKRVLLLLVTGLFMSLFAVTSTASAQTGGSFFDPFNGYNSGFWQKADGYSNGNMFNCTWRANNVSMTSL"
    "GEMRLALTSPSYNKFDCGENRSVQTYGYGLYEVRMKPAKNTGIVSSFFTYTGPTDGTPWDEIDIEFLGKDTT"
    "KVQFNYYTNGAGNHEKIVDLGFDAANAYHTYAFDWQPNSIKWYVDGQLKHTATNQIPTTPGKIMMNLWNGTG"
    "VDEWLGSYNGVNPLYAHYDWVRYTKK"
)
REFERENCE_HASH = "c3a08061210fc3c3fbd27d8835d697dbd87934aaaa7a5fc7d7d5dea03c5d4c63"


def iter_report_priority_enzyme(root: Path) -> Iterator[dict]:
    """Read the alkaline arm of Figure 3B for CelA203 from B. subtilis B110."""
    if sha256(NATURAL_REFERENCE.encode("ascii")).hexdigest() != REFERENCE_HASH:
        raise ValueError("CelA203 natural sequence integrity check failed")
    reference = _chain(
        NATURAL_REFERENCE, "natural_reference", copy_number=None,
        reference_accession="QRY06288.1",
        sequence_locator="https://www.ncbi.nlm.nih.gov/protein/QRY06288.1",
        nucleotide_accession="MW233898.1",
        sequence_terms="https://www.ncbi.nlm.nih.gov/genbank/about/",
        sequence_provenance="Unmodified 242-residue source CDS translation, GenBank MW233898.1 CDS 1–729.",
    )
    # The pH 9 markers overlap. Their centers were recovered from the distinct
    # incoming Tris and outgoing glycine trace segments with extra reading tolerance.
    tris = "Tris–HCl"
    glycine = "glycine–NaOH"
    for ph, buffer_name, series, x, y, tolerance in (
        (8, tris, "tris", 2178, 192, 1.5),
        (8.5, tris, "tris", 2235, 201, 1.5),
        (9, tris, "tris", 2292, 206, 2),
        (9, glycine, "glycine", 2292, 216, 2),
        (9.5, glycine, "glycine", 2348, 224, 1.5),
        (10, glycine, "glycine", 2405, 232, 1.5),
        (10.5, glycine, "glycine", 2462, 246, 1.5),
    ):
        yield _row(
            STUDY, ARTICLE, f"Figure 3B, pH {ph}, {buffer_name}. Methods, Effects of pH and Temperature",
            STUDY, "GH16", f"cela203-b110-{series}-ph{ph}-4c-24h",
            "enzyme_relative_activity_denominator_unresolved", INPUT,
            domain="enzyme", evidence_role="candidate", label_kind="interval", unit="percent",
            construct_name="Purified recombinant CelA203, B. subtilis B110",
            parent_id="cela203_bacillus_subtilis_b110", batch_id="cela203_figure3b",
            sequence_status="reference_only", chains=[reference],
            candidate_status="assayed_terminal_sequence_and_normalization_pending",
            measurement={
                **_digitized(x, y, 826.5, 183.3, tolerance, FIGURE, FIGURE_HASH),
                "denominator": None,
                "source_axis": "Figure 3B relative activity (%) after preincubation",
                "source_trace_overlap": ph == 9,
            },
            exposure={
                "ph": ph, "temperature_c": 4, "duration_h": 24, "buffer": buffer_name,
                "challenge_type": "buffered_ph_preincubation",
                "duration_source": "Methods, Fig. 3B caption and Results each specify 24 h.",
                "duration_conflict": {"discussion_h": 48, "status": "24 h from the assay-specific sources"},
            },
            readout={
                "ph": 6.5, "temperature_c": 50, "duration_min": 5, "buffer": "20 mM PBS",
                "assay": "DNS reducing-sugar assay", "substrate": "barley β-glucan",
                "readout_conditions_source": "Fig. 3B caption and Methods, Effects of pH and Temperature",
            },
            construct_metadata={
                "organism": "Bacillus subtilis", "strain": "B110",
                "source_context": "Barley β-glucan hydrolysis for brewing and feed",
                "material": "Affinity-purified recombinant preparation",
                "assembly_evidence": "Fig. 2 and S1 report monomer and tetramer. Zymography assigns activity to the tetramer.",
                "terminal_evidence_gap": (
                    "The deposited reference includes the N-terminal hydrophobic segment. "
                    "The paper reports a C-terminal His tag, but no intact assay material mass or end sequencing. "
                    "The SEC mass estimates do not resolve processing or exact junction residues."
                ),
            },
            notes=(
                "The study gives no Figure 3B normalization reference or replicate count. "
                "Published error bars are separate from graph reading intervals. The 20 mM pH-profile "
                "buffer concentration is specified for Figure 3A and left unset for Figure 3B exposure."
            ),
            redistribution="reviewed", terms_url=ARTICLE_TERMS,
            rights_basis=(
                "Adapted from Huang and colleagues, J. Microbiol. Biotechnol. 32 (2022), Figure 3B, "
                f"doi:{STUDY}. The version-of-record title page ({ARTICLE_PDF}) declares CC BY, "
                f"and the journal's linked copyright page ({COPYRIGHT_POLICY}) specifies CC BY 4.0. "
                "The plotted data were converted to numerical intervals. The figure image is linked by URL and digest."
            ),
        )
