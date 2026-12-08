"""Normalize additional published Protein L process and readout facts for a future release.

The input CSV records anonymous materials and table values. Source IDs and the common
assay conditions are declared by panel below, with no sequence or mutation metadata.

The 40-row affinity candidates member in the supplied expansion archive adds no new
process observations. Its nine ACRO BLI rows match the normalized Table 2 values
already included here. Its 31 Tosoh ELISA rows measure soluble protein-extract screens
rather than chromatography performance. Those rows remain in the original archive
and are held outside this adapter. The two Tosoh column observations here instead
come from Example 53, Table 40.
"""

from __future__ import annotations

import csv
from collections.abc import Iterator
from dataclasses import dataclass
from pathlib import Path

from build_affinity import FAMILIES, Row, rights

INPUT = Path("datasets/alkaliprotein/inputs/protein_l_process_increment.csv")
CYTIVA = "US20250196025A1"
TOSOH = "US20250002543A1"
ACRO = "CN121226505A"
SOURCE_INFO = {
    CYTIVA: ("GB2203640.4", "https://patents.google.com/patent/US20250196025A1/en"),
    TOSOH: ("WO2023074642A1", "https://patents.google.com/patent/US20250002543A1/en"),
    ACRO: ("CN202411403687.3", "https://patents.google.com/patent/CN121226505A/zh"),
}


@dataclass(frozen=True)
class Panel:
    source_id: str
    task_id: str
    alkali_molar: float
    mode: str
    denominator: str
    minutes_per_cycle: int | None = None
    residence_min: int | None = None
    duration_h: int | None = None
    temperature_c: int | None = None


INITIAL_DBC = "same_resin_start_dbc10"
DBC = "column_dbc10"
PANELS = {
    "cytiva_112": Panel(CYTIVA, DBC, 0.1, "packed_column_cip", INITIAL_DBC, minutes_per_cycle=15),
    "cytiva_100_equiv": Panel(CYTIVA, DBC, 0.1, "accelerated_static_column_incubations", INITIAL_DBC, residence_min=4),
    "cytiva_300": Panel(CYTIVA, DBC, 0.3, "packed_column_cip", INITIAL_DBC, minutes_per_cycle=15, residence_min=3),
    "cytiva_500": Panel(CYTIVA, DBC, 0.5, "packed_column_cip", INITIAL_DBC, minutes_per_cycle=15, residence_min=4),
    "tosoh_static": Panel(
        TOSOH, "static_igg_binding_capacity", 0.5, "packed_column_static_hold",
        "same_resin_pre_exposure_static_adsorbed_igg", duration_h=17, temperature_c=25,
    ),
    "acro_bli": Panel(
        ACRO, "bli_binding_response", 0.1, "solution_incubation",
        "same_material_pre_exposure_bli_signal", duration_h=24,
    ),
}


def conditions(panel: Panel, checkpoint: int | None, loading: float | None) -> tuple[Row, list[Row]]:
    true_cycles = checkpoint if panel.minutes_per_cycle is not None else None
    duration = panel.duration_h
    if true_cycles is not None:
        duration = true_cycles * panel.minutes_per_cycle / 60
    exposure = {
        "ph": None,
        "alkali": "NaOH",
        "alkali_molar": panel.alkali_molar,
        "temperature_c": panel.temperature_c,
        "duration_h": duration,
        "cycles": true_cycles,
        "minutes_per_cycle": panel.minutes_per_cycle,
        "reported_exposure_mode": panel.mode,
        "ligand_loading_mg_ml": loading,
    }
    steps = []
    if true_cycles is not None:
        steps.append({"step": "alkali_contact_per_cycle", "duration_min": panel.minutes_per_cycle})
    if panel.mode == "accelerated_static_column_incubations":
        exposure.update(
            equivalent_cycles=checkpoint,
            minutes_per_equivalent_cycle=15,
            reported_incubation_block_h=4,
            duration_h=25 if checkpoint == 100 else None,
        )
        steps.extend([
            {"step": "acidic_strip", "ph": 2.3},
            {"step": "column_equilibration", "ph": 7.2},
            {"step": "static_alkali_incubation", "duration_h": 4, "timing_role": "reported_nominal_block"},
        ])
    if panel.mode == "solution_incubation":
        exposure["temperature_reported"] = "room temperature"
        steps.extend([{"step": "solution_alkali_incubation", "duration_h": 24}, {"step": "neutralization"}])
    if panel.mode == "packed_column_static_hold":
        steps.extend([
            {"step": "alkali_pass_through_column"},
            {"step": "static_alkali_hold", "duration_h": 17},
            {"step": "neutralization_by_buffer_wash", "buffer_ph": 7.5},
        ])
    return exposure, steps


def readout_for(panel: Panel, pre: float | None) -> Row:
    if panel.task_id == DBC:
        return {
            "assay_format": "packed_affinity_column",
            "target": "Trastuzumab",
            "target_mg_ml": 2,
            "breakthrough_pct": 10,
            "residence_min": panel.residence_min,
            "pre_residence_min": 4 if pre is not None and panel is PANELS["cytiva_112"] else None,
            "equilibration_ph": 7.2,
            "elution_ph": None if panel.mode == "accelerated_static_column_incubations" else 2.5,
        }
    if panel.source_id == TOSOH:
        return {
            "assay_format": "packed_affinity_column_static_adsorption",
            "target": "human immunoglobulin preparation",
            "target_mg_ml": 60,
            "measurement": "static_adsorbed_amount_from_eluate_absorbance_280_nm",
        }
    return {
        "assay_format": "ForteBio Octet 96e BLI",
        "target": "sensor_immobilized_biotinylated_Trastuzumab",
        "ligand_state": "soluble_after_neutralization",
        "ligand_concentration_nm": 50,
    }


def number(raw: Row, field: str) -> float | None:
    return float(raw[field]) if raw[field] else None


def iter_affinity_increment(root: Path) -> Iterator[Row]:
    """Yield source-attributed process/readout measurements for a future dataset build."""
    with (root / INPUT).open(newline="", encoding="utf-8") as stream:
        for raw in csv.DictReader(stream):
            if raw["status"] == "faulty_residence_time":
                continue
            if raw["status"] != "measured":
                raise ValueError(f"Unknown evidence status at {raw['source_locator']}")
            panel = PANELS[raw["series"]]
            study_id, source_url = SOURCE_INFO[panel.source_id]
            material = raw["material_key"]
            checkpoint = int(raw["checkpoint"]) if raw["checkpoint"] else None
            pre = number(raw, "initial_dbc_mg_ml")
            post = number(raw, "remaining_dbc_mg_ml")
            printed = number(raw, "printed_retention_pct")
            loading = number(raw, "ligand_loading_mg_ml")
            computed = 100 * post / pre if pre is not None and post is not None else None
            value = printed if printed is not None else computed
            if value is None:
                raise ValueError(f"Missing measured label at {raw['source_locator']}")
            exposure, steps = conditions(panel, checkpoint, loading)
            yield {
                "source_id": panel.source_id,
                "source_url": source_url,
                "source_locator": raw["source_locator"],
                "study_id": study_id,
                "family_id": FAMILIES["Protein L"],
                "local_id": f"process-vnext:{raw['series']}:{material}:{checkpoint or 'end'}",
                "domain": "affinity",
                "task_id": panel.task_id,
                "construct_name": material,
                "construct_metadata": {"sequence_release_scope": "process_observation_only"},
                "sequence_status": "unknown",
                "chains": [],
                "exposure": exposure,
                "protocol_steps": steps,
                "readout": readout_for(panel, pre),
                "measurement": {
                    "value": value,
                    "lower": None,
                    "upper": None,
                    "pre": pre,
                    "post": post,
                    "pre_post_unit": "mg/mL resin" if pre is not None else None,
                    "denominator": panel.denominator,
                    "reported_value": printed,
                    "recomputed_value": computed,
                    "label_origin": "published_retention" if printed is not None else "ratio_of_published_rounded_capacities",
                    "trajectory_id": f"{raw['series']}:{material}",
                    "baseline_checkpoint": 1 if raw["series"] == "cytiva_100_equiv" else None,
                },
                "unit": "percent",
                "label_kind": "point",
                "evidence_role": "direct",
                "input_path": INPUT.as_posix(),
                **rights(panel.source_id),
            }
