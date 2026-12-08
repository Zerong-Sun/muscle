"""Local observations of alkaline exposure from a dairy enzyme study."""

from hashlib import sha256
from pathlib import Path
from typing import Iterator

from build_enzymes import INITIAL, _chain, _row
from build_enzymes_increment import _digitized


INPUT = Path("datasets/alkaliprotein/build_report_second_enzyme.py")
STUDY = "10.1016/j.lwt.2024.117234"
ARTICLE = f"https://doi.org/{STUDY}"
FIGURE = "https://ars.els-cdn.com/content/image/1-s2.0-S0023643824015172-gr3_lrg.jpg"
FIGURE_HASH = "7b2216ad3e15f7020e69b76098dc174a48baaf37fa9ba1b5b09488d72d651ad8"
NCBI_TERMS = "https://www.ncbi.nlm.nih.gov/genbank/about/"
ARTICLE_TERMS = "https://creativecommons.org/licenses/by-nc/4.0/"

LACL = (
    "MQANLQWLDDPEVFRVNQLPAHSDHHYYHDTAEFKTGSRFIKSLNGAWRFNFAKTPAERPVDFYQPDFDATD"
    "FDTIQVPGHIELAGYGQIQYINTLYPWEGKIYRRPPYTLNQDQLTPGLFSDAADNTVGSYLKTFDLDDAFKG"
    "QRIIIQFQGVEEALYVWLNGHFIGYAEDSFTPSEFDLTPYIQDQGNVLAVRVYKRSTAAFIEDQDMFRFSGI"
    "FRDVNILAEPASHITDLDIRPVPNANLKSGELNITTKVTGEPATLALTVKDHDGRVLTSQTQTGSGSVTFDT"
    "MLFDQLHLWSPQTPYLYQLTIEVYDADHQLLEVVPYQFGFRTVELRDDKVIYVNNKRLVINGVNRHEWNAHT"
    "GRVISMADMRADIQTMLANNINADRTCHYPDQLPWYQLCDEAGIYLMAENNLESHGSWQKMGAIEPSYNVPG"
    "DNPHWLAAVIDRARSNYEWFKNHPSIIFWSLGNESYAGEDIAAMQAFYKEHDDSRLVHYEGVVYTPELKDRI"
    "SDVESRMYEKPQNIVAYLEDNPTKPFLDCEYMHDMGNSLGGMQSYNDLIDKYPMYQGGFIWDFIDQALFVHD"
    "PITDQDVLRYGGDFDERHSDYEFSGDGLMFADRTPKPAMQEVKYYYGLHK"
)
LACM = (
    "MAYTNNQLHVIYGDGSLGLQGANFHYLFSYERGGLESLVVNDKEWLYRTPTPIFWRATTDNDHGSGFSVKSA"
    "QWYAADKFSTCQDIELTVDDQPVTPLPIAPLNNKYTDHEIATKVSLAYHFVTTTVPSTIVTVTYTVTADGQI"
    "NIATHYSGQSDLPELPAFGLRFIMPTTATGFDYTGLSGETYPDRLAGATHGQFHVDSLPVTPYLVPQECGMH"
    "MQTEQVTVTRSTTQNNADHDNTPFSLTFSQADAPFAFSCLPYTAAELENATHMEELPLARRTVLSIYGAVRG"
    "VGGIDSWGTDVEAPYHIPADQDIDFSFNIHF"
)


def iter_report_second_enzyme(root: Path) -> Iterator[dict]:
    """Yield six samples from the pH 9 arm of the purified LpLacLM series."""
    chains = []
    for sequence, subunit, accession, expected_hash in (
        (LACL, "LacL", "TPV65575.1", "2b9b2403926a658c352895bb1f03f72e78b292b585036ca309b3443b0f96e8e1"),
        (LACM, "LacM", "TPV65574.1", "74d8cdcf8509b63af2b38d2faad74a14f3b671c0b2bd8bfea9e1047a949f0151"),
    ):
        if sha256(sequence.encode("ascii")).hexdigest() != expected_hash:
            raise ValueError(f"LpLacLM reference sequence integrity check failed for {accession}")
        chains.append(_chain(
            sequence, f"{subunit}_natural_reference", copy_number=1,
            reference_accession=accession,
            sequence_locator=f"https://www.ncbi.nlm.nih.gov/protein/{accession}",
            sequence_terms=NCBI_TERMS,
            sequence_provenance="The paper links this genomic translation to the expressed subunit.",
        ))

    # Figure 3d blue trace. Centers were cross-checked against the adjoining line segments.
    # Section 3.2 supplies the 20 min value, so that plotted cell is entered only once.
    digitized = (
        (40, 2215, 2310), (60, 2401, 2376), (80, 2587, 2424),
        (100, 2773, 2433), (120, 2959, 2447),
    )
    observations = [(20, "point", {"value": 29.17, "source_evidence_type": "author_text"})]
    observations.extend(
        (minutes, "interval", _digitized(x, y, 2447, 1697, 1, FIGURE, FIGURE_HASH))
        for minutes, x, y in digitized
    )
    for minutes, label_kind, measurement in observations:
        yield _row(
            STUDY, ARTICLE, f"§§2.8.1 and 3.2; Figure 3d pH 9 blue series, {minutes} min",
            STUDY, "GH2", f"lplaclm-ylbgnl-s7-ph9-4c-{minutes}min",
            "enzyme_residual_activity_after_alkali", INPUT,
            domain="enzyme", evidence_role="auxiliary", label_kind=label_kind, unit="percent",
            construct_name="Purified recombinant LpLacLM heterodimer",
            parent_id="lplaclm_lactiplantibacillus_plantarum_ylbgnl_s7",
            batch_id="lplaclm_figure3d", sequence_status="reference_only", chains=chains,
            candidate_status="assayed_terminal_sequence_pending",
            measurement={
                **measurement, "denominator": INITIAL,
                "denominator_source": "§3.2 original activity; Figure 3d time-zero baseline",
                "assay_replicates_reported": 3,
            },
            exposure={
                "ph": 9, "temperature_c": 4, "duration_h": minutes / 60,
                "challenge_type": "buffered_ph_preincubation",
                "buffer_context": "§2.8.1 lists borate for pH 8–9; it does not directly identify the Figure 3d buffer.",
            },
            readout={
                "temperature_c": 50, "substrate": "o-nitrophenyl β-D-galactopyranoside (oNPG)",
                "assay": "β-galactosidase hydrolytic activity after preincubation",
                "readout_ph_context": "The authors give optimal pH 7, but §2.8.1 does not pin down the residual assay pH.",
            },
            construct_metadata={
                "organism": "Lactiplantibacillus plantarum", "strain": "YLBGNL-S7",
                "material": "Purified recombinant heterodimer, Fig. 2",
                "source_context": "Dairy lactose hydrolysis and galactooligosaccharide production",
                "construct_evidence": "§§2.4–2.5 and 3.1 link two full native reference chains to the assayed heterodimer.",
                "terminal_evidence_gap": (
                    "The expressed insert and tag junctions were not deposited. "
                    "The affinity-purified subunits lack measured termini and exact masses."
                ),
            },
            notes=(
                "Time zero defines the normalization baseline. The plotted intervals capture digitization tolerance. "
                "The baseline-height 120 min signal has no reported detection limit."
            ),
            redistribution="unresolved", terms_url=ARTICLE_TERMS,
            rights_basis=(
                "The version of record is CC BY-NC 4.0. NCBI GenBank supplies the native references separately. "
                "This local adapter stores original article and figure locators and normalized observations."
            ),
        )
