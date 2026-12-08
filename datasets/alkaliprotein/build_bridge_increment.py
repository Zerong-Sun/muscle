"""Normalize antibody degradation bridge observations against primary source tables.

FDA BLA 761072, Chemistry Review, printed pp. 108 and 141, documents joint
physical, functional, charge, and peptide measurements after phosphate-buffer
stress. It identifies one lot per product in §3.2.R.3.3.3. Measurements are linked
at the parent-lot / endpoint time, without claiming that assays used one aliquot.
Only numbers and paraphrased factual findings are carried over from the FDA review.

Evans et al. 2024, Table 2 and Methods, DOI 10.1080/19420862.2024.2341641,
documents a common high-pH final panel but does not identify the lot or aliquots.
Its control ranges combine controls across stress conditions. These are reported
as context, with no inferred before/after subtraction or batch linkage.
"""

from __future__ import annotations

from collections.abc import Iterator
from pathlib import Path

Row = dict
CODE_PATH = "datasets/alkaliprotein/build_bridge_increment.py"
FDA = "FDA-BLA-761072"
FDA_REPORT = "https://www.accessdata.fda.gov/drugsatfda_docs/nda/2017/761072Orig1s000ChemR.pdf"
EVANS = "10.1080/19420862.2024.2341641"
FDA_TERMS = "https://www.copyright.gov/title17/92chap1.html#105"
EVANS_TERMS = "https://creativecommons.org/licenses/by-nc/4.0/"

FDA_LOTS = (
    ("US-licensed Remicade", "BEM34013P1", "us"),
    ("PF-06438179", "Z09719", "pfe"),
    ("EU-approved Remicade", "1RMA64104", "eu"),
)
# Order follows the three result columns, which differ from the lot-count header.
# US non-reducing CGE IgG is held because the source text reports a double sign.
FDA_RESULTS = (
    ("functional", "igg_cell_potency_delta", "TNF-dependent cell apoptosis inhibition", "potency", (-25, -13, -17)),
    ("physical", "igg_sec_monomer_delta", "SE-HPLC", "monomer", (-0.6, -0.9, -0.6)),
    ("physical", "igg_sec_hmms_delta", "SE-HPLC", "high-molecular-mass species", (0.1, 0.4, 0.2)),
    ("physical", "igg_sec_lmms_delta", "SE-HPLC", "low-molecular-mass species", (0.5, 0.5, 0.5)),
    ("physical", "igg_nr_cge_intact_delta", "non-reducing CGE", "intact IgG", (None, -3.9, -3.8)),
    ("physical", "igg_nr_cge_fragment_delta", "non-reducing CGE", "fragment", (3.8, 3.9, 3.8)),
    ("charge", "igg_ice_acidic_delta", "imaged capillary isoelectric focusing", "acidic fraction", (46.0, 56.7, 50.4)),
    ("charge", "igg_ice_main_delta", "imaged capillary isoelectric focusing", "main fraction", (-16.5, -44.1, -27.5)),
    ("charge", "igg_ice_basic_delta", "imaged capillary isoelectric focusing", "basic fraction", (-29.5, -12.6, -22.9)),
    ("charge", "igg_ice_cpb_acidic_delta", "imaged capillary isoelectric focusing", "acidic fraction", (58.5, 58.8, 58.9)),
    ("charge", "igg_ice_cpb_main_delta", "imaged capillary isoelectric focusing", "main fraction", (-59.1, -58.4, -60.4)),
    ("charge", "igg_ice_cpb_basic_delta", "imaged capillary isoelectric focusing", "basic fraction", (-0.6, -0.4, 1.8)),
)
FDA_EXPOSURE = {
    "ph": 8.0,
    "alkali": None,
    "alkali_molar": None,
    "temperature_c": 40,
    "duration_h": 336,
    "cycles": None,
    "buffer": "sodium phosphate",
    "buffer_molar": 0.020,
    "sample_state": "reconstituted and diafiltered antibody drug product",
    "challenge_type": "combined_mild_alkaline_ph_and_heat",
}
EVANS_EXPOSURE = {
    "ph": None,
    "alkali": None,
    "alkali_molar": None,
    "temperature_c": 37,
    "duration_h": 360,
    "duration_basis": "reported stress endpoint at end of schedule up to 15 days",
    "cycles": None,
    "nominal_buffer_ph_methods": 8.5,
    "panel_ph_table": 8.6,
    "buffer": "sodium phosphate",
    "buffer_molar": 0.100,
    "sample_state": "full-length bispecific IgG drug substance",
    "challenge_type": "combined_mild_alkaline_ph_and_heat",
}
EVANS_RESULTS = (
    ("functional", "igg_cell_relative_potency", "bioassay", "potency", 32, 101, 109, "reference_standard"),
    ("chemical", "igg_cdr_deamidated_fraction", "LC-MS/MS", "CDR deamidation", 76.5, 11.7, 13.3, "corresponding_peptide_forms"),
    ("chemical", "igg_fc_deamidated_fraction", "LC-MS/MS", "Fc deamidation group 1", 47.3, 3.6, 8.0, "corresponding_peptide_forms"),
    ("chemical", "igg_fc_deamidated_fraction", "LC-MS/MS", "Fc deamidation group 2", 1.4, 0.5, 0.6, "corresponding_peptide_forms"),
    ("charge", "igg_iec_main_fraction", "ion-exchange chromatography", "main peak", 16.7, 77.3, 79.8, "chromatographic_peak_area"),
    ("charge", "igg_iec_acidic_fraction", "ion-exchange chromatography", "acidic peaks", 79.7, 16.2, 16.8, "chromatographic_peak_area"),
    ("charge", "igg_iec_basic_fraction", "ion-exchange chromatography", "basic peaks", 3.6, 3.9, 6.6, "chromatographic_peak_area"),
    ("physical", "igg_nr_ce_sds_lmws_fraction", "non-reducing CE-SDS", "low-molecular-weight species", 7.8, 1.2, 1.8, "ce_sds_peak_area"),
    ("physical", "igg_r_ce_sds_lmws_fraction", "reducing CE-SDS", "low-molecular-weight species", 2.9, 0.5, 0.5, "ce_sds_peak_area"),
    ("physical", "igg_sec_monomer_fraction", "SE-HPLC", "monomer", 98.5, 98.9, 99.0, "detectable_sec_peak_area"),
    ("physical", "igg_sec_hmws_fraction", "SE-HPLC", "high-molecular-weight species", 1.4, 1.0, 1.1, "detectable_sec_peak_area"),
)


def base(source_id: str, source_url: str, material: str, local_id: str, domain: str, task: str) -> Row:
    return {
        "source_id": source_id,
        "source_url": source_url,
        "study_id": source_id,
        "family_id": "therapeutic_IgG",
        "local_id": local_id,
        "domain": domain,
        "task_id": task,
        "construct_name": material,
        "sequence_status": "unknown",
        "chains": [],
        "input_path": CODE_PATH,
        "evidence_role": "auxiliary",
    }


def fda_rows() -> Iterator[Row]:
    for index, (material, lot, market) in enumerate(FDA_LOTS):
        sample_id = f"{FDA}:inflx:ph8:t14:{lot}"
        linkage = {
            "bridge_panel_id": f"{FDA}:inflx:ph8:t14",
            "bridge_sample_id": sample_id,
            "bridge_linkage_scope": "same_parent_lot_and_stress_timepoint",
            "aliquot_linkage": "unreported",
        }
        source = {
            "batch_id": f"{FDA}:{lot}",
            "construct_metadata": {"reported_lot": lot, "antibody_identity": "infliximab"},
            "exposure": FDA_EXPOSURE,
            "redistribution": "reviewed",
            "terms_url": FDA_TERMS,
            "rights_basis": "Factual measurements or paraphrased reviewer findings from the public FDA assessment.",
        }
        for domain, task, assay, attribute, values in FDA_RESULTS:
            value = values[index]
            if value is None:
                continue
            readout = {"assay": assay, "attribute": attribute}
            if domain == "charge":
                readout["carboxypeptidase_b_treatment"] = "_cpb_" in task
            yield {
                **base(FDA, FDA_REPORT, material, f"inflx:{market}:{task}", domain, task),
                **source,
                "source_locator": f"Printed p. 108, change from T=0, {assay}, {attribute}; lot linkage §3.2.R.3.3.3 p. 141",
                "readout": readout,
                "label_kind": "point",
                "unit": "percentage_point",
                "measurement": {
                    **linkage,
                    "value": value,
                    "denominator": "change_from_same_lot_t0",
                    "absolute_before_after_values_available": False,
                },
            }
        for peptide in ("H7", "H16", "H38"):
            yield {
                **base(FDA, FDA_REPORT, material, f"inflx:{market}:deamidation:{peptide}", "chemical", "igg_peptide_deamidation_direction"),
                **source,
                "source_locator": f"Printed p. 141, §3.2.R.3.3.3, peptide {peptide}",
                "readout": {"assay": "LC-MS peptide mapping", "reported_peptide": peptide},
                "label_kind": "qualitative",
                "unit": "direction",
                "measurement": {
                    **linkage,
                    "qualitative_value": "increase",
                    "denominator": "relative_to_same_lot_t0",
                    "site_assignment_scope": "source_peptide_label_only",
                },
                "site_measurements": [{
                    "reported_peptide": peptide,
                    "scope": "source_reported_peptide",
                    "endpoint": "deamidation",
                    "residue_position": None,
                }],
            }


def evans_rows() -> Iterator[Row]:
    for index, (domain, task, assay, attribute, value, control_low, control_high, denominator) in enumerate(EVANS_RESULTS, 1):
        yield {
            **base(EVANS, f"https://doi.org/{EVANS}", "Undisclosed commercial bispecific IgG", f"evans-t2-high-ph:{index:02}", domain, task),
            "source_locator": f"Table 2, high-pH final stress column, {assay}, {attribute}; Methods, Forced Degradation Studies",
            "exposure": EVANS_EXPOSURE,
            "protocol_steps": [{"step": "post_stress_buffer_exchange_into_formulation_buffer"}],
            "readout": {"assay": assay, "attribute": attribute},
            "label_kind": "point",
            "unit": "percent",
            "measurement": {
                "value": value,
                "denominator": denominator,
                "control_range_min": control_low,
                "control_range_max": control_high,
                "control_range_scope": "aggregate_of_controls_for_all_stress_conditions",
                "bridge_panel_id": f"{EVANS}:table2:high_ph_final",
                "bridge_linkage_scope": "common_final_stress_panel",
                "aliquot_linkage": "unreported",
            },
            "redistribution": "unresolved",
            "terms_url": EVANS_TERMS,
            "rights_basis": "Publisher CC BY-NC 4.0. Transcribed numerical panel retained for local review.",
        }


def iter_bridge_increment(root: Path) -> Iterator[Row]:
    """Yield FDA lot-linked observations and the locally reviewed Evans panel."""
    if not (root / CODE_PATH).is_file():
        raise FileNotFoundError(root / CODE_PATH)
    yield from fda_rows()
    yield from evans_rows()
