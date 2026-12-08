"""Open-literature observations with audited assay and construct provenance."""

from hashlib import sha256
from pathlib import Path
from typing import Iterator

from build_enzymes import CC_BY, INITIAL, _chain, _rights, _row
from build_enzymes_increment import _digitized


INPUT = Path("datasets/alkaliprotein/build_observation_increment.py")
SOYBEAN_DOI = "10.1021/acs.jafc.5c03141"
SOYBEAN_ARTICLE = "https://pmc.ncbi.nlm.nih.gov/articles/PMC12512182/"
SOYBEAN_ARCHIVE = "https://pmc-oa-opendata.s3.amazonaws.com/PMC12512182.1/"
SOYBEAN_FIGURE = SOYBEAN_ARCHIVE + "jf5c03141_0001.jpg"
SOYBEAN_FIGURE_SHA256 = "722dc5fd058b4f769d8c00614b15a98c81b8a0a9b2f8f80790f6abe5d604ca92"
SOYBEAN_PDF = SOYBEAN_ARCHIVE + "PMC12512182.1.pdf"
SOYBEAN_PDF_SHA256 = "c3845495d20e77d655b6e24438f035296f1f6650f61389fbe340e7f46e7de8f9"


def _soybean_chain():
    sequence = (
        "GSPEFGDSARILLQHGGFVQRSSTNFVLNNKRFYFNGFNAYWLMYMASDPSTRPKVTAVLQQASNHGLTVARTWAFSDGG"
        "YRALQVSPGSYDEKVFRGLDFVVSEAGKYGVRLILSLVNNWKDFGGKNQYVQWVKEHGQYVNSEDDFFSHPIAKQHYKNH"
        "IKAVLTRKNTITGVAYKDDPAIFAWELMNEPRSQHDNSGKVIQQWVIEMAAYVKSIDSNHLLEIGLEGFYGETMPEKKQI"
        "NPGYQLIGTDFISNNLVHQVDFATMHLYPEQWLPGSNEAAQVAFVDKWLQTHIQDAKNVLAKPIVVGEFGKSLKSYSVVE"
        "RDNYLSKMYNAIYSSASSGGPCAGGLFWQLMAQGMDGFRDGYEVVFEESPSTTRIIDQQSHKMSSIA"
    )
    digest = "f4a0dba6b2d60e93a28fc2e37704d8b58f891d1b451967d285b5099e566123d4"
    if sha256(sequence.encode("ascii")).hexdigest() != digest:
        raise ValueError("GmMAN19-1 deposited polymer sequence has changed")
    return _chain(
        sequence, "reference_structure_chain", 1, reference_accession="I1NBK5",
        sequence_locator="https://www.rcsb.org/fasta/entry/9M20/display",
        sequence_duplicate_confirmation="https://www.rcsb.org/fasta/entry/9M21/display",
        sequence_terms="https://www.rcsb.org/pages/policies",
        reference_residues="GSPEF followed by I1NBK5 residues 29–410",
    )


def _soybean_row(local_id, locator, task, role, kind, unit, exposure, measurement, readout, notes=None):
    return _row(
        SOYBEAN_DOI, SOYBEAN_ARTICLE, locator, SOYBEAN_DOI, "GH5", local_id, task, INPUT,
        domain="enzyme", evidence_role=role, label_kind=kind, unit=unit,
        construct_name="GmMAN19-1", parent_id="gmman19-1_glyma_19g223000",
        sequence_status="reference_only", chains=[_soybean_chain()],
        candidate_status="assayed_expression_terminal_link_unresolved",
        construct_metadata={
            "organism": "Glycine max",
            "structures": ["9M20", "9M21"],
            "construct_crosswalk": (
                "Both deposited chains are identical. PDB tags GSPEF precede residues 29–410; "
                "the article reports an additional Gly-Ser and describes Cys28 as the mature start. "
                "The assayed chain has no independently confirmed terminal sequence."
            ),
        },
        exposure=exposure, measurement=measurement, readout=readout, notes=notes,
        **_rights(CC_BY),
    )


def _soybean_activity():
    task = "enzyme_residual_activity_after_alkali"
    readout = {
        "assay": "DNS reducing-end activity", "substrate": "locust bean gum",
        "assay_wavelength_nm": 540,
    }
    # Figure 1C, not 1A (reaction-pH activity). The publisher JPEG is
    # 626×564 pixels, y0=516 and y100=344 in the bottom-left panel.
    for ph, x, y in ((8, 200, 362), (8.6, 215, 411), (9, 224, 511),
                     (9.6, 239, 516), (10.4, 259, 516), (10.6, 264, 516)):
        buffer = "phosphate" if ph == 8 else "glycine–NaOH"
        exposure = {
            "ph": ph, "temperature_c": 4, "duration_h": 16, "buffer": buffer,
            "challenge_type": "buffered_ph_preincubation",
        }
        measurement = {
            **_digitized(x, y, 516, 344, 3, SOYBEAN_FIGURE, SOYBEAN_FIGURE_SHA256),
            "denominator": INITIAL, "assay_replicates_reported": 3,
        }
        label_kind = "interval"
        if ph == 8:
            # One observation: keep the author's bound and the chart center,
            # without adding a duplicate figure-derived supervised label.
            measurement.update(
                lower=80, upper=None, lower_inclusive=False,
                source_evidence_type="author_reported_lower_bound_with_figure_coordinate",
                interval_basis=None,
            )
            label_kind = "right_censored"
        if ph in {8, 8.6}:
            measurement["bridge_panel_id"] = f"gmman19-1-figure1-ph{ph}"
        yield _soybean_row(
            f"gmman19-1-fig1c-ph{ph}", "Figure 1C and Results, Biochemical Characterization",
            task, "candidate", label_kind, "percent", exposure, measurement, readout,
            "Figure-reading tolerance describes graphical precision. A figure-baseline signal does not determine the analytical detection limit.",
        )


def _soybean_cd():
    task = "far_uv_cd_after_alkali_exposure"
    # Figure 1D reports 16 h at the indicated pH. It does not assign
    # an incubation temperature to the CD samples or link exact aliquots.
    for ph in (8, 8.6, 9.4):
        exposure = {
            "ph": ph, "duration_h": 16, "temperature_c": None,
            "challenge_type": "buffered_ph_preincubation",
        }
        measurement = {
            "denominator": None, "source_figure_url": SOYBEAN_FIGURE,
            "source_figure_sha256": SOYBEAN_FIGURE_SHA256,
        }
        readout = {
            "assay": "far-UV circular dichroism", "temperature_c": 25,
            "spectral_range_nm": [190, 260], "path_length_mm": 1, "protein_concentration_um": 20,
            "instrument_scans_per_spectrum": 3,
        }
        if ph in {8, 8.6}:
            measurement["bridge_panel_id"] = f"gmman19-1-figure1-ph{ph}"
        if ph == 8:
            measurement["reported_description"] = "Spectrum consistent with a folded conformation after 16 h."
            yield _soybean_row(
                "gmman19-1-fig1d-ph8", "Figure 1D and Results, Biochemical Characterization",
                task, "auxiliary", "qualitative", "qualitative", exposure, measurement, readout,
                "The paper describes the conformation qualitatively. Individual stressed aliquot linkage is unavailable.",
            )
            continue
        # At 200 nm the green and teal trajectories separate. Pixel
        # positions refer to page 4 rendered at 300 dpi with pdftoppm.
        y = {8.6: 1092, 9.4: 1119}[ph]
        center = round(40 * (1167 - y) / (1167 - 930), 1)
        measurement.update(
            lower=round(center - 2, 1), upper=round(center + 2, 1),
            digitized_center=center, digitization_tolerance_mdeg=2,
            interval_basis="figure_reading_interval",
            source_evidence_type="digitized_spectrum_at_200_nm",
            source_pdf_url=SOYBEAN_PDF, source_pdf_sha256=SOYBEAN_PDF_SHA256,
            source_pdf_page=4, source_render_dpi=300, source_x_pixel=1456, source_y_pixel=y,
        )
        readout["wavelength_nm"] = 200
        note = "Chart reading of blank-subtracted ellipticity. Separate CD sample identity is unavailable."
        if ph == 9.4:
            note += " The pH 9.4 plot legend lies outside the Methods' summarized 5.5–9.0 range."
        yield _soybean_row(
            f"gmman19-1-fig1d-ph{ph}-200nm", "Figure 1D; Circular Dichroism Methods",
            task, "auxiliary" if ph < 9 else "conflict", "interval", "mdeg",
            exposure, measurement, readout, note,
        )


def iter_observation_increment(root: Path) -> Iterator[dict]:
    """Yield observations without resampling the same assay across evidence views."""
    yield from _soybean_activity()
    yield from _soybean_cd()
