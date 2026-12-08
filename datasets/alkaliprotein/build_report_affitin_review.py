"""Normalize six locally reviewed Affitin SPR endpoints from Figure 6."""

from collections.abc import Iterator
from pathlib import Path

from build_affinity import Row, rights


INPUT = Path("datasets/alkaliprotein/affitin_2014_source_review.md")
SOURCE_ID = "10.1016/j.jbiotec.2014.10.006"
ARTICLE_URL = f"https://doi.org/{SOURCE_ID}"
MANUSCRIPT_SHA256 = "398e65bede58eb3de91444eebb6185a621a6879037f349f37b4622aac9b38426"
FIGURE_RENDER_SHA256 = "85ee164e47d4eb38a9cc483f20f7de8286b809c080c83a6ac7791f672c99763b"
FIGURE_LAST_X = 922
PLOT_DURATION_MIN = 1440
TOLERANCE_PCT_POINTS = 2

# Rows are ordered by the pH 11, 12 and 13 legend symbols in each panel.
PANELS = (
    ("6B", "D1Sso7d", 981, 687, (698, 682, 658)),
    ("6C", "D1Sso7d-DM", 1430, 1135, (1132, 1153, 1167)),
)


def iter_report_affitin_review(root: Path) -> Iterator[Row]:
    """Yield the reviewed final markers from the two alkaline SPR panels."""
    for panel, construct, zero_y, hundred_y, markers_y in PANELS:
        for ph, marker_y in zip((11, 12, 13), markers_y, strict=True):
            duration_conflict = ph == 13
            center = round(100 * (zero_y - marker_y) / (zero_y - hundred_y))
            yield {
                "source_id": SOURCE_ID,
                "source_url": ARTICLE_URL,
                "source_locator": f"Figure {panel}, pH {ph} final marker. Methods §2.9 and Discussion §4.",
                "study_id": SOURCE_ID,
                "family_id": "sso7d_affitin",
                "local_id": f"affitin-2014-{construct.lower()}-ph{ph}-figure-final",
                "task_id": "spr_percent_active_after_alkali_denominator_unresolved",
                "domain": "affinity",
                "construct_name": construct,
                "construct_metadata": {
                    "material": "Soluble recombinant Affitin",
                    "construct_locator": "Methods §§2.1–2.2 and Figure 1D",
                    "terminal_evidence": "Actual tag junction and termini remain unresolved.",
                },
                "parent_id": "affitin_2014_d1sso7d",
                "batch_id": f"affitin_2014_figure_{panel.lower()}",
                "sequence_status": "unknown",
                "chains": [],
                "evidence_role": "candidate",
                "candidate_status": "assayed_terminal_sequence_and_normalization_pending",
                "label_kind": "interval",
                "unit": "percent",
                "input_path": INPUT.as_posix(),
                "measurement": {
                    "lower": center - TOLERANCE_PCT_POINTS,
                    "upper": center + TOLERANCE_PCT_POINTS,
                    "denominator": None,
                    "digitized_center": center,
                    "digitization_tolerance_pct_points": TOLERANCE_PCT_POINTS,
                    "interval_basis": "figure_reading_interval",
                    "source_evidence_type": "digitized_marker",
                    "source_axis": "% active",
                    "source_figure_locator": "Author manuscript JBIOTEC-D-14-00857R1.pdf, page 31, Figure 6",
                    "source_figure_pdf_sha256": MANUSCRIPT_SHA256,
                    "source_figure_sha256": FIGURE_RENDER_SHA256,
                    "source_figure_render": "PyMuPDF 2×, 1190 × 1684 pixels, top-left origin",
                    "source_x_pixel": FIGURE_LAST_X,
                    "source_y_pixel": marker_y,
                    "axis_zero_x_pixel": 326,
                    "axis_1500_min_x_pixel": 947,
                    "axis_zero_y_pixel": zero_y,
                    "axis_hundred_y_pixel": hundred_y,
                },
                "exposure": {
                    "ph": ph,
                    "alkali": "NaOH",
                    "alkali_molar": None,
                    "temperature_c": None,
                    "duration_h": None if duration_conflict else PLOT_DURATION_MIN / 60,
                    "figure_endpoint_minutes_approx": PLOT_DURATION_MIN,
                    "discussion_duration_h": 25 if duration_conflict else None,
                    "duration_basis": "conflicting_figure_and_discussion" if duration_conflict else "figure_approximate",
                    "reported_exposure_mode": "solution_incubation",
                },
                "protocol_steps": [{"step": "neutralization", "buffer": "HBSEP", "buffer_ph": 7.4}],
                "readout": {
                    "assay_format": "SPR on CM5 after neutralization",
                    "target": "immobilized human IgG1",
                    "immobilized_target_ru": 1600,
                    "affitin_concentration_nm": 500,
                    "buffer": "HBSEP",
                    "ph": 7.4,
                },
                "notes": "Intervals reflect graph reading uncertainty. The paper does not define its percent-active reference.",
                **rights(SOURCE_ID),
            }
