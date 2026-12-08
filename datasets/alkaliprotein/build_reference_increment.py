"""Benign food-protein and therapeutic reference measurements after alkaline exposure.

Yamasaki et al. deposited the mature A1 ovalbumin experimentally linked to the
alkali-treated DSC trace as 1UHG. Canonical sequence letters retain serine at
phosphorylated or epimerized residues, whose chemistry is recorded separately.
Ishimaru et al. verify the recombinant coding sequence, but their preparation's
N-terminal proteoform was not measured. Arii et al. 2003 explicitly found both
retained and removed initiator methionine in a comparable bacterial preparation.
Those measurements therefore retain coding-chain references only.
"""

from __future__ import annotations

from collections.abc import Iterator
from pathlib import Path

CODE_PATH = "datasets/alkaliprotein/build_reference_increment.py"
YAMASAKI = "10.1074/jbc.M305926200"
ISHIMARU = "10.1002/pro.398"
INSULIN_PATENT = "US20260216297A1"
FACTS = "https://www.copyright.gov/help/faq/faq-protect.html"
CC_BY = "https://creativecommons.org/licenses/by/4.0/"
OVA_REFERENCE = "https://www.uniprot.org/uniprotkb/P01012/entry"
OVA_COORDINATES = "https://www.rcsb.org/structure/1UHG"
OVA_CLONE = "https://www.ncbi.nlm.nih.gov/nuccore/V00383.1"
INSULIN_REFERENCE = "https://www.uniprot.org/uniprotkb/P01308/entry"

# UniProt P01012 SV 2. The 1UHG polymer entity corresponds to residues 2–386.
OVA_CODING_CHAIN = (
    "MGSIGAASMEFCFDVFKELKVHHANENIFYCPIAIMSALAMVYLGAKDSTRTQINKVVRF"
    "DKLPGFGDSIEAQCGTSVNVHSSLRDILNQITKPNDVYSFSLASRLYAEERYPILPEYLQ"
    "CVKELYRGGLEPINFQTAADQARELINSWVESQTNGIIRNVLQPSSVDSQTAMVLVNAIV"
    "FKGLWEKAFKDEDTQAMPFRVTEQESKPVQMMYQIGLFRVASMASEKMKILELPFASGTM"
    "SMLVLLPDEVSGLEQLESIINFEKLTEWTSSNVMEERKIKVYLPRMKMEEKYNLTSVLMA"
    "MGITDVFSSSANLSGISSAESLKISQAVHAAHAEINEAGREVVGSAEAGVDAASVSEEFR"
    "ADHPFLFCIKHIATNAVLFFGRCVSP"
)
MATURE_OVA = OVA_CODING_CHAIN[1:]
INSULIN_CHAINS = (
    ("A", "GIVEQCCTSICSLYQLENYCN"),
    ("B", "FVNQHLCGSHLVEALYLVCGERGFFYTPKT"),
)
OVA_RECOMBINANT = (
    ("WT", (), 69.8, 78.9, 9.1),
    ("S164A", ("S164A",), 70.8, 75.6, 4.8),
    ("S236A", ("S236A",), 70.4, 79.3, 8.9),
    ("S320A", ("S320A",), 69.3, 73.8, 4.5),
    ("S164A/S320A", ("S164A", "S320A"), 71.3, 71.8, 0.5),
    ("R142A", ("R142A",), 69.8, 75.6, 5.8),
    ("R142A/S320A", ("R142A", "S320A"), 70.0, 71.2, 1.2),
)


def base(source_id: str, local_id: str, material: str, family: str, domain: str, task: str, unit: str) -> dict:
    url = f"https://doi.org/{source_id}"
    if source_id == INSULIN_PATENT:
        url = f"https://patents.google.com/patent/{INSULIN_PATENT}/en"
    return {
        "source_id": source_id,
        "source_url": url,
        "study_id": source_id,
        "family_id": family,
        "local_id": local_id,
        "domain": domain,
        "task_id": task,
        "unit": unit,
        "construct_name": material,
        "input_path": CODE_PATH,
    }


def albumin_exposure(temperature_c: int, duration_h: int, retest_ph: int) -> tuple[dict, list[dict]]:
    return (
        {
            "ph": 10.0, "alkali": "NaOH", "alkali_molar": None,
            "temperature_c": temperature_c, "duration_h": duration_h, "cycles": None,
            "buffer": "glycine-NaOH", "buffer_molar": 0.1,
            "challenge_type": "combined_alkaline_ph_and_heat",
        },
        [{"step": "post_alkali_sephadex_buffer_exchange", "buffer": "sodium phosphate", "ph": retest_ph}],
    )


def ova_a1_rows() -> Iterator[dict]:
    exposure, steps = albumin_exposure(30, 168, 6)
    source = {
        "sequence_status": "verified_reconstructed",
        "chains": [{
            "sequence": MATURE_OVA,
            "chain_role": "ovalbumin",
            "copy_number": 1,
            "source_url": OVA_COORDINATES,
            "source_locator": "1UHG polymer entity 1, mature A1 ovalbumin; canonical residues P01012 2–386",
        }],
        "construct_metadata": {
            "parent_accession": "P01012",
            "mature_chain": "P01012 residues 2–386",
            "sample_preparation": "A1 ovalbumin purified from fresh hen egg white",
            "starting_phosphorylation": "two phosphoserines in A1 material",
            "glycan_status": "native N-glycosylation detected in the crystal; bulk glycoform distribution unreported",
            "canonical_sequence_url": OVA_REFERENCE,
            "resolved_assemblies": "monomer; distinct molecules in the asymmetric unit are not independent samples",
        },
        "exposure": exposure,
        "protocol_steps": steps,
        "evidence_role": "direct",
        "redistribution": "reviewed",
        "terms_url": CC_BY,
        "rights_basis": "Yamasaki, Takahashi and Hirose (2003), publisher CC BY; mature chain cross-checked against 1UHG and UniProt P01012.",
    }
    linkage = {
        "bridge_panel_id": f"{YAMASAKI}:A1-alkali",
        "bridge_sample_id": f"{YAMASAKI}:A1-alkali:post-exchange",
        "bridge_linkage_scope": "same_alkali_treated_and_buffer_exchanged_parent_preparation",
    }
    material = "Hen A1 ovalbumin"
    family = "ovalbumin"
    yield {
        **base(YAMASAKI, "a1-ova-dsc-tm", material, family, "physical", "reference_thermal_transition_shift_after_alkali", "degC"),
        **source,
        "source_locator": "Figure 1a and 1c; Materials and Results, pp. 35525–35526",
        "readout": {"assay": "differential scanning calorimetry", "retest_ph": 6, "thermal_scan_c_per_min": 1},
        "label_kind": "point",
        "measurement": {
            **linkage,
            "value": 7.8, "pre": 77.7, "post": 85.5,
            "denominator": "untreated_purified_a1_temperature_midpoint",
            "post_crystallization_technical_check_tm_c": 85.1,
        },
    }
    yield {
        **base(YAMASAKI, "a1-ova-crystal-serine-epimerization", material, family, "chemical", "ovalbumin_serine_epimerization_presence", "presence"),
        **source,
        "source_locator": "Figure 3a–c; comparison of crystal structure with native ovalbumin; 1UHG",
        "protocol_steps": [*steps, {"step": "crystallization_of_post_exchange_sample"}],
        "readout": {"assay": "X-ray diffraction", "structure_id": "1UHG", "resolution_angstrom": 1.9},
        "label_kind": "qualitative",
        "measurement": {
            **linkage,
            "qualitative_value": "d_serine_observed_in_crystal_at_specified_positions",
            "denominator": "crystallized_fraction; bulk occupancy not measured",
        },
        "site_measurements": [
            {
                "chain_role": "ovalbumin",
                "reported_position": pos,
                "position_numbering": "mature_ovalbumin_without_initiator_methionine",
                "uniprot_position": pos + 1,
                "endpoint": "serine_epimerization",
                "qualitative_value": "d_serine",
            }
            for pos in (164, 236, 320)
        ],
    }


def recombinant_ova_rows() -> Iterator[dict]:
    exposure, steps = albumin_exposure(50, 24, 7)
    for name, substitutions, pre, post, delta in OVA_RECOMBINANT:
        chain = list(OVA_CODING_CHAIN)
        for change in substitutions:
            mature_position = int(change[1:-1])
            if chain[mature_position] != change[0]:
                raise ValueError(f"Inconsistent reference residue for {change}")
            chain[mature_position] = change[-1]
        yield {
            **base(ISHIMARU, f"recombinant-ova:{name.lower()}", f"Recombinant hen ovalbumin {name}",
                   "ovalbumin", "physical", "reference_thermal_transition_shift_after_alkali", "degC"),
            "source_locator": f"Table I, {name}; Methods, RNA extraction and cloning, vector construction, and alkaline treatment",
            "parent_id": "P01012",
            "sequence_status": "reference_only",
            "chains": [{
                "sequence": "".join(chain),
                "copy_number": None,
                "chain_role": "encoded_ovalbumin",
                "source_url": OVA_CLONE,
                "source_locator": "V00383.1 coding reference and published residue substitutions",
            }],
            "construct_metadata": {
                "substitution_numbering": "mature_ovalbumin",
                "substitutions": substitutions,
                "sample_preparation": "recombinant E. coli periplasmic fraction",
                "terminal_processing_status": "untested in this preparation",
                "terminal_processing_comparison": "Arii et al. 2003 detected both Met-retained and Met-removed termini in comparable periplasmic ovalbumin",
                "terminal_processing_comparison_url": "https://doi.org/10.1271/bbb.67.368",
                "ptm_status": "not characterized lot-by-lot in this panel",
            },
            "exposure": {**exposure, "protein_concentration_mg_ml": 1.0},
            "protocol_steps": steps,
            "readout": {"assay": "temperature-dependent circular dichroism", "wavelength_nm": 222, "retest_ph": 7,
                        "thermal_scan_c_per_min": 1},
            "measurement": {"value": delta, "pre": pre, "post": post, "denominator": "untreated_same_coding_construct_tm"},
            "label_kind": "point",
            "evidence_role": "auxiliary",
            "redistribution": "reviewed",
            "terms_url": FACTS,
            "rights_basis": "Normalized factual measurements from Ishimaru et al. 2010 with separately attributed public sequence references.",
        }


def insulin_rows() -> Iterator[dict]:
    panel = f"{INSULIN_PATENT}:example5"
    batch = f"{panel}:W-06"
    for local_id, domain, task, unit, value, assay, storage_h in (
        ("fibrillation-lag-fold", "physical", "insulin_fibrillation_lag_vs_formulation_control", "fold", 3.67, "nephelometry", None),
        ("related-substances-initial", "chemical", "insulin_other_related_substances_fraction", "percent", 1.85, "HPLC", 0),
        ("related-substances-two-weeks", "chemical", "insulin_other_related_substances_fraction", "percent", 3.70, "HPLC", 336),
    ):
        locator = "Example 5, Figure 10" if storage_h is None else "Example 5, Figure 12"
        measurement = {
            "value": value,
            "bridge_panel_id": panel,
            "bridge_sample_id": batch if storage_h in (None, 0) else f"{batch}:stored-{storage_h}h",
            "bridge_linkage_scope": "same_neutralized_parent_formulation" if storage_h in (None, 0) else "post_storage_aliquot",
        }
        if storage_h is None:
            measurement["denominator"] = "mean_lag_of_zero_minute_control_formulation"
            measurement["readout_replicates"] = 14
        else:
            measurement["denominator"] = "reported_other_related_substances_percentage"
            measurement["average_other_five_formulations_pct"] = 1.52 if storage_h == 0 else 3.03
        yield {
            **base(INSULIN_PATENT, f"example5:w06:{local_id}", "Human insulin API", "insulin", domain, task, unit),
            "source_locator": f"{locator}; W-06 (50-minute exposure)",
            "batch_id": batch,
            "sequence_status": "verified_reconstructed",
            "chains": [
                {"sequence": chain, "chain_role": role, "copy_number": 1, "source_url": INSULIN_REFERENCE,
                 "source_locator": f"P01308 mature insulin {role} chain"}
                for role, chain in INSULIN_CHAINS
            ],
            "construct_metadata": {
                "api_identity": "mature regular human insulin",
                "composition": "one A and one B chain per hormone molecule",
                "covalent_connectivity": "A6–A11, A7–B7, A20–B19 disulfides in reference insulin",
                "supplier_and_lot": "not disclosed",
            },
            "exposure": {"ph": None, "alkali": "NaOH", "alkali_molar": 0.05, "temperature_c": None,
                         "duration_h": 50 / 60, "cycles": None, "sample_state": "solubilized insulin API"},
            "protocol_steps": [
                {"step": "neutralization", "ph": 7.4},
                {"step": "formulation_excipients_added_after_neutralization"},
            ],
            "readout": {
                "assay": assay, "formulation": "U-500 Example 5 W-06",
                "storage_after_neutralization_h": storage_h, "storage_temperature_c": 37 if storage_h else None,
                "assay_temperature_c": 37 if storage_h is None else None,
                "post_exposure_mechanical_challenge": "300 RPM agitation during fibrillation readout" if storage_h is None else None,
            },
            "label_kind": "point",
            "measurement": measurement,
            "evidence_role": "direct",
            "redistribution": "reviewed",
            "terms_url": FACTS,
            "rights_basis": "Normalized measurement facts from public patent Example 5; insulin chain identity from reviewed UniProt P01308.",
        }


def iter_reference_increment(root: Path) -> Iterator[dict]:
    """Yield primary-source food and therapeutic reference observations."""
    if not (root / CODE_PATH).is_file():
        raise FileNotFoundError(root / CODE_PATH)
    yield from ova_a1_rows()
    yield from recombinant_ova_rows()
    yield from insulin_rows()
