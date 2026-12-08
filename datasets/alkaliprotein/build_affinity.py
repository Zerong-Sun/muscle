"""Normalize published, non-pathogen measurements from affinity purification studies."""

from __future__ import annotations

import csv
import json
import re
from collections.abc import Iterator
from pathlib import Path
from typing import Any

Row = dict[str, Any]

BASE = Path("outputs/alkali-db-v0.1/alkali_v0.1.duckdb")
NEXT = Path("outputs/alkali-next")
PROCESS = NEXT / "dbc-near-cytiva/enrichment/process-metadata.csv"
CC_BY = "https://creativecommons.org/licenses/by/4.0/"
FACTS = "https://www.copyright.gov/help/faq/faq-protect.html"

PROCESS_ONLY_SCAFFOLDS = {"Protein A", "Protein L"}

FAMILIES = {
    "Protein A": "industrial_protein_a_affinity",
    "Protein L": "industrial_kappa_affinity",
    "synthetic_tpr": "synthetic_tpr_ch1_affinity",
    "synthetic_three_helix_bundle": "synthetic_three_helix_haptoglobin_affinity",
    "vhh": "anti_human_growth_hormone_vhh",
    "nanoCLAMP": "nanoclamp_yeast_sumo_affinity",
}
STATUSES = {
    "exact": "verified_complete",
    "verified_disclosed_complete_chain": "verified_complete",
    "reconstructed_verified": "verified_reconstructed",
    "core_only": "reference_only",
    "repeated_core_known_expression_terminal_boundaries_unverified": "reference_only",
}
EVIDENCE = {"eligible": "direct", "duplicate": "candidate", "held": "conflict"}

CSV_INPUTS = {
    "dbc-calibration/external-direct/verified_dbc.csv": None,
    "dbc-calibration/external-search/verified_material_dbc.csv": "amsphere_a3_manufacturer",
    "dbc-near-cytiva/additional-sources/bailinke-table4-material.csv": "CN118530317A",
    "dbc-near-cytiva/additional-sources/external-cn121717882.csv": None,
    "dbc-near-cytiva/additional-sources/external-navigo.csv": "WO2024126837A1",
    "dbc-near-cytiva/additional-sources/external-repligen.csv": "US20200238197A1",
    "dbc-near-cytiva/new-supplier/cn123192044a_panel_hold.csv": None,
    "dbc-near-cytiva/new-supplier/merck_dbc10_graph_intervals.csv": None,
    "dbc-near-cytiva/followup/source-direct/jiannenglong_dbc10_bound.csv": "CN105481954A",
    "dbc-near-cytiva/followup/source-direct/nanomicro_material_graph_intervals.csv": "CN112341663B",
    "dbc-near-cytiva/followup/source-direct/tosoh_material_graph_intervals.csv": "tosoh_technical_data",
    "dbc-near-cytiva/followup/source-literature/avantor-prochieva-dbc10-graph.csv": "avantor_prochieva",
    "dbc-near-cytiva/followup/source-literature/hitachi-table5-material-dbc10.csv": "US20200047084A1",
    "weak-evidence/affinity-cmzmb-point-pairs.csv": None,
    "weak-evidence/affinity-material-evidence.csv": None,
}


def csv_rows(path: Path) -> Iterator[Row]:
    with path.open(newline="", encoding="utf-8") as stream:
        yield from csv.DictReader(stream)


def first(row: Row, *keys: str) -> Any:
    return next((row[k] for k in keys if row.get(k) not in (None, "")), None)


def num(row: Row, *keys: str) -> float | None:
    raw = first(row, *keys)
    return float(raw) if raw is not None else None


def integer(row: Row, *keys: str) -> int | None:
    raw = first(row, *keys)
    return int(float(raw)) if raw is not None else None


def rights(source_id: str) -> Row:
    if source_id == "10.3390/purification2020004":
        return {
            "redistribution": "reviewed",
            "terms_url": CC_BY,
            "rights_basis": "CC BY 4.0, Serban et al. (2026). Adapted measurements and source locators.",
        }
    if source_id == "10.7554/eLife.102788":
        return {
            "redistribution": "reviewed",
            "terms_url": "https://elifesciences.org/terms",
            "rights_basis": "CC BY journal and related content, Kang et al. (2025). Adapted measurements.",
        }
    if re.fullmatch(r"(US|WO|EP|CN)\d+[A-Z]\d*", source_id, re.I):
        return {
            "redistribution": "reviewed",
            "terms_url": FACTS,
            "rights_basis": "Normalized facts from the identified public patent disclosure. Patent rights are source-specific.",
        }
    return {
        "redistribution": "unresolved",
        "rights_basis": "Source-specific redistribution terms for this evidence were not verified.",
    }


def assay_conditions(row: Row) -> tuple[Row, Row]:
    alkali_molar = num(row, "naoh_m")
    nominal = num(row, "nominal_naoh_m")
    exposure = {
        "ph": None,
        "alkali": "NaOH" if alkali_molar is not None or nominal is not None else None,
        "alkali_molar": alkali_molar,
        "nominal_alkali_molar": nominal,
        "temperature_c": num(row, "temperature_c", "exposure_temperature_c"),
        "temperature_min_c": num(row, "temperature_min_c"),
        "temperature_max_c": num(row, "temperature_max_c"),
        "temperature_tolerance_c": num(row, "temperature_tolerance_c"),
        "duration_h": num(row, "exposure_h", "cumulative_alkali_h", "cumulative_alkali_contact_h", "total_contact_h"),
        "duration_min_h": num(row, "exposure_h_min"),
        "duration_max_h": num(row, "exposure_h_max"),
        "cycles": integer(row, "cycles", "actual_cip_cycles"),
        "cycles_min": integer(row, "cycles_min"),
        "cycles_max": integer(row, "cycles_max"),
        "actual_flow_segments": integer(row, "actual_flow_segments", "actual_contact_segments"),
        "program_cycles": integer(row, "program_cycles_reported", "reported_program_cycles"),
        "cycle_equivalents": integer(row, "cycle_equivalents", "equivalent_cycles"),
        "minutes_per_cycle": num(row, "minutes_per_cycle", "minutes_per_cip", "single_wash_contact_min"),
        "pre_contact_alkali_flow_min": num(row, "pre_contact_alkali_flow_min"),
        "reported_exposure_mode": first(row, "exposure_mode", "exposure_format", "contact_mode"),
        "matrix": first(row, "coupling_support", "base_matrix"),
        "coupling": first(row, "coupling_chemistry", "coupling_method"),
        "ligand_loading_mg_ml": num(
            row, "measured_ligand_loading_mg_ml", "ligand_loading_mg_ml_gel", "ligand_loading_mg_ml",
            "ligand_density_mg_ml", "bound_loading_mg_ml_gel",
        ),
        "ligand_loading_value": num(row, "ligand_loading_value"),
        "ligand_loading_unit": first(row, "ligand_loading_unit"),
        "ligand_loading_basis": first(row, "ligand_loading_evidence"),
        "flow_column_volumes": num(row, "cip_column_volumes"),
        "flow_velocity_cm_h": num(row, "exposure_flow_cm_h", "alkali_flow_cm_h"),
        "ligand_feed_mg_ml": num(row, "ligand_feed_mg_ml", "coupling_feed_mg_ml_gel"),
        "ligand_feed_nmol_ml": num(row, "ligand_feed_nmol_ml"),
        "condition_notes": first(row, "condition_notes"),
    }
    readout = {
        "assay_format": first(row, "assay_format", "material_format"),
        "target": first(row, "target_detail", "target", "analyte", "feed"),
        "breakthrough_pct": num(row, "assay_breakthrough_pct", "observed_breakthrough_pct"),
        "residence_min": num(row, "binding_residence_min", "dbc_residence_min", "assay_residence_min", "assay_contact_min"),
        "target_mg_ml": num(row, "target_mg_ml", "dbc_feed_mg_ml", "ig_g_feed_mg_ml", "assay_igg_mg_ml"),
        "retention_reference": first(row, "reference_readout", "denominator"),
        "bed_volume_ml": num(row, "dbc_bed_volume_ml", "bed_volume_ml", "assay_column_bed_ml"),
        "loading_flow_ml_min": num(row, "dbc_feed_flow_ml_min", "load_flow_ml_min"),
        "residence_evidence": first(row, "dbc_residence_evidence"),
    }
    if readout["breakthrough_pct"] is None and row["endpoint"] == "column_dbc10":
        readout["breakthrough_pct"] = 10
    return exposure, readout


def steps_for(exposure: Row) -> list[Row]:
    steps = []
    flow = exposure.get("pre_contact_alkali_flow_min")
    if flow is not None:
        steps.append({"step": "pre_contact_alkali_flow", "duration_min": flow})
    contact = exposure.get("minutes_per_cycle")
    if contact is not None:
        steps.append({"step": "alkali_contact_per_cycle", "duration_min": contact})
    return steps


def chains_for(row: Row) -> tuple[str, list[Row]]:
    status = STATUSES.get(row.get("sequence_status"), "unknown")
    sequence = first(row, "sequence")
    if sequence is None or status == "unknown":
        return "unknown", []
    chain = {
        "sequence": sequence,
        "chain_role": "affinity_ligand",
        "copy_number": None,
        "source_locator": first(row, "sequence_locator"),
        "source_url": first(row, "sequence_source_url", "sequence_url", "source_url", "url"),
    }
    return status, [chain]


def base_rows(root: Path) -> Iterator[Row]:
    import duckdb

    process = {r["measurement_id"]: r for r in csv_rows(root / PROCESS)}
    with duckdb.connect(str(root / BASE), read_only=True) as db:
        cursor = db.execute(
            """
            SELECT c.*, s.url AS publication_url, m.source_record
            FROM measurement_catalog AS c
            JOIN sources AS s USING (source_id)
            JOIN measurements AS m USING (measurement_id)
            ORDER BY c.source_id, c.measurement_id
            """
        )
        keys = [d[0] for d in cursor.description]
        for values in cursor.fetchall():
            row = dict(zip(keys, values, strict=True))
            yield from normalize_base(row, process.get(row["measurement_id"], {}))


def normalize_base(row: Row, process: Row) -> Iterator[Row]:
    endpoint = row["endpoint"]
    raw = json.loads(row["source_record"])
    conditions = {**raw, **row, **{k: v for k, v in process.items() if v not in ("", None)}}
    exposure, readout = assay_conditions(conditions)
    if endpoint == "column_dbc10" and row["source_id"] == "repligen_ch1_us20250059258a1":
        # The main text and caption disagree on molarity.
        exposure["alkali_molar"] = None
    source_id = row["source_id"]
    if source_id == "elife_102788_hgh_vhh":
        source_id = "10.7554/eLife.102788"
    patent = re.search(r"/patent/([A-Z]{2}\d+[A-Z]\d*)/", row["publication_url"])
    if patent:
        source_id = patent[1]

    process_only = row["scaffold_family"] in PROCESS_ONLY_SCAFFOLDS
    status, chains = "unknown", []
    if not process_only and row["scaffold_family"] != "nanoCLAMP" and source_id != "10.7554/eLife.102788":
        status, chains = chains_for(conditions)
    evidence = EVIDENCE[row["training_status"]]
    if row["scaffold_family"] == "Protein L":
        evidence = "candidate"
    label_kind = "point"
    unit = "percent"
    measurement = {
        "value": row["label_value"],
        "lower": None,
        "upper": None,
        "pre": row["pre_value"],
        "post": row["post_value"],
        "pre_post_unit": row["readout_unit"] if row["pre_value"] is not None or row["post_value"] is not None else None,
        "denominator": None,
        "reported_value": row["reported_retention_pct"],
        "label_origin": row["label_origin"],
        "evidence_url": row["url"],
    }
    if row["label_origin"] == "paired_raw_values":
        measurement["denominator"] = "same_construct_pre_exposure"
    elif row["label_origin"] == "published_retention_only":
        measurement["denominator"] = "published_initial_or_untreated_response"
    elif endpoint == "static_qmax":
        measurement.update(lower=raw["reported_retention_bound_pct"], lower_inclusive=False, denominator="initial_qmax")
        label_kind = "right_censored"
        evidence = "auxiliary"
    elif endpoint == "elisa_ec50":
        unit = "relative_ec50"
        measurement.update(
            value=raw.get("reported_post_normalized_ec50"),
            pre=raw.get("reported_pre_normalized_ec50"),
            post=raw.get("reported_post_normalized_ec50"),
            pre_post_unit=unit,
            denominator="different_condition_specific_wt",
        )
    elif endpoint == "resin_eluate_fluorescence":
        # These are class-level descriptions, recorded once per class below.
        return
    elif row["reported_retention_pct"] is not None:
        measurement["value"] = row["reported_retention_pct"]
    if label_kind == "point" and measurement["value"] is None:
        label_kind = "qualitative"

    yield {
        "source_id": source_id,
        "source_url": row["publication_url"],
        "source_locator": row["locator"],
        "study_id": row["source_family"],
        "family_id": FAMILIES[row["scaffold_family"]],
        "local_id": row["measurement_id"],
        "domain": "affinity",
        "task_id": endpoint,
        "construct_name": row["source_construct_id"],
        "sequence_status": status,
        "chains": chains,
        "construct_metadata": {
            "reported_label": raw.get("source_construct_label") if chains else None,
            "scaffold_subgroup": row["scaffold_subgroup"],
            "construct_format": raw.get("construct_format"),
            "oligomer_order_reported": raw.get("oligomer_order"),
            "sequence_status_upstream": row["sequence_status"],
            "sequence_release_scope": "process_observation_only" if process_only else None,
        },
        "exposure": exposure,
        "readout": readout,
        "protocol_steps": steps_for(exposure),
        "label_kind": label_kind,
        "measurement": measurement,
        "unit": unit,
        "evidence_role": evidence,
        "duplicate_of": row["duplicate_of"],
        "notes": "; ".join(row["qc_flags"] or []),
        "input_path": BASE.as_posix(),
        **rights(source_id),
    }


def annotate_readout(row: Row, label_kind: str, measurement: Row) -> None:
    if label_kind in {"interval", "right_censored"}:
        lower_strict = row.get("retention_low_inclusive") == "false" or row.get("value_relation") == ">"
        measurement["lower_inclusive"] = not lower_strict
    if label_kind in {"interval", "left_censored"}:
        upper_strict = row.get("retention_high_inclusive") == "false" or row.get("value_relation") == "<"
        measurement["upper_inclusive"] = not upper_strict


def external_label(row: Row) -> tuple[str, Row]:
    value = num(row, "label_value", "observed_center_pct", "retention_graph_center_pct", "retention_pct")
    lower = num(row, "retention_low_pct", "observed_lower_pp")
    upper = num(row, "retention_high_pct", "observed_upper_pp")
    pre = num(row, "pre_value", "pre_value_mg_ml", "pre_value_mg_ml_resin")
    post = num(row, "post_value", "post_value_mg_ml", "post_value_mg_ml_resin")
    pre_lower = num(row, "pre_low_mg_ml", "pre_lower_mg_ml")
    pre_upper = num(row, "pre_high_mg_ml", "pre_upper_mg_ml")
    post_lower = num(row, "post_low_mg_ml", "post_lower_mg_ml")
    post_upper = num(row, "post_high_mg_ml", "post_upper_mg_ml")
    if pre is None and pre_lower == pre_upper:
        pre = pre_lower
    if post is None and post_lower == post_upper:
        post = post_lower
    if value is None and pre is not None and pre > 0 and post is not None:
        value = 100 * post / pre
    relation = first(row, "value_relation", "observed_relation")
    if lower is None and relation in {">", ">=", "ge"}:
        lower, value = value, None
    if upper is None and relation in {"<", "<=", "le"}:
        upper, value = value, None

    if lower is not None and upper is not None and lower != upper:
        label_kind = "interval"
    elif lower is not None and upper is None:
        label_kind = "right_censored"
    elif upper is not None and lower is None:
        label_kind = "left_censored"
    elif relation == "qualitative" or (value is None and lower is None):
        label_kind = "qualitative"
    else:
        label_kind = "point"
        value = value if value is not None else lower
        lower = upper = None

    denominator = first(row, "denominator", "reference_readout")
    if not denominator and pre is not None and post is not None:
        denominator = "same_material_pre_exposure"
    if not denominator and row["endpoint"] in {"column_dbc10", "column_dbc_retention"}:
        denominator = "reported_initial_capacity"
    measurement = {
        "value": value if label_kind == "point" else None,
        "lower": lower,
        "upper": upper,
        "pre": pre,
        "post": post,
        "pre_post_unit": first(row, "readout_unit", "capacity_unit"),
        "pre_lower": pre_lower,
        "pre_upper": pre_upper,
        "post_lower": post_lower,
        "post_upper": post_upper,
        "pre_graph_center": num(row, "pre_center_mg_ml"),
        "post_graph_center": num(row, "post_center_mg_ml"),
        "denominator": denominator,
        "reported_value": num(row, "reported_retention_pct"),
        "reported_center": value if label_kind == "interval" else None,
        "relation": relation,
        "interval_type": first(row, "observed_interval_role"),
        "qualitative_value": first(row, "qualitative_observation", "reported_retention_panel_statement"),
        "reported_retention_header_h": num(row, "reported_retention_header_h"),
        "reported_retention_matches_h": num(row, "reported_retention_matches_h"),
        "reported_retention_qc": first(row, "reported_retention_qc"),
    }
    if measurement["pre_post_unit"] is None and row["endpoint"] == "column_dbc10":
        if any(v is not None for v in (pre, post, pre_lower, pre_upper, post_lower, post_upper)):
            measurement["pre_post_unit"] = "mg/mL resin"
    annotate_readout(row, label_kind, measurement)
    return label_kind, measurement


def external_rows(root: Path) -> Iterator[Row]:
    has_paired_or_percent_rows = {
        "verified_dbc.csv", "external-cn121717882.csv", "external-navigo.csv",
        "merck_dbc10_graph_intervals.csv", "jiannenglong_dbc10_bound.csv",
    }
    for subpath, default_source in CSV_INPUTS.items():
        path = NEXT / subpath
        for row_index, row in enumerate(csv_rows(root / path), start=1):
            source_id = first(row, "source_id") or default_source
            if row.get("record_id") == "merck-resin-b-fig2-50h":
                # The 50-hour graph interval is the canonical measurement for this experiment.
                continue
            study_id = first(row, "source_family", "source_series_id") or source_id
            url = row["source_url"]
            publication_url = url.split("#", 1)[0]
            if source_id == "US11014129B2":
                study_id = "WO2015034566A1"
            if source_id == "tosoh_technical_data":
                source_id = row["material_id"] + "_technical_data"
            if source_id == "10.3390/purification2020004":
                study_id = source_id
                publication_url = "https://doi.org/10.3390/purification2020004"
            exposure, readout = assay_conditions(row)
            if path.name == "affinity-material-evidence.csv":
                if row.get("cycle_count_relation") == "=":
                    exposure["cycles"] = integer(row, "reported_cycles")
                exposure["reported_cycles"] = integer(row, "reported_cycles")
                exposure["reported_cycles_relation"] = first(row, "cycle_count_relation")
                if row.get("equivalent_cycles"):
                    exposure["minutes_per_equivalent_cycle"] = num(row, "minutes_per_cycle_or_equivalent")
                else:
                    exposure["minutes_per_cycle"] = num(row, "minutes_per_cycle_or_equivalent")
            label_kind, measurement = external_label(row)
            measurement["evidence_url"] = url
            evidence = "auxiliary"
            if path.name in has_paired_or_percent_rows and row.get("sequence_status") == "verified_disclosed_complete_chain":
                evidence = "direct"
            if label_kind == "qualitative" and path.name == "cn123192044a_panel_hold.csv":
                evidence = "candidate"
            if row.get("value_relation") == "approximate":
                evidence = "auxiliary"

            endpoint = row["endpoint"]
            family = FAMILIES["Protein A"]
            if source_id == "iba-regeneration":
                family = "commercial_strep_tag_affinity"
            elif source_id == "US20200047084A1":
                family = "industrial_affinity_material_unknown"
            elif endpoint not in {"column_dbc10", "column_dbc_retention", "binding_capacity_unspecified"}:
                family = "industrial_affinity_material_unknown"
            yield {
                "source_id": source_id,
                "source_url": publication_url,
                "source_locator": first(row, "source_locator", "locator"),
                "study_id": study_id,
                "family_id": family,
                "local_id": first(row, "measurement_id", "record_id") or f"{source_id}:panel:{row_index}",
                "domain": "affinity",
                "task_id": endpoint,
                "construct_name": first(row, "material_id", "trajectory_id", "material_label") or f"{source_id}:material-panel",
                "sequence_status": "unknown",
                "chains": [],
                "construct_metadata": {
                    "sequence_status_upstream": first(row, "sequence_status", "ligand_sequence_status"),
                    "vendor": first(row, "vendor", "material_vendor"),
                    "construct_scope": "material_or_immobilized_ligand",
                    "sequence_release_scope": "process_observation_only",
                },
                "exposure": exposure,
                "readout": readout,
                "protocol_steps": steps_for(exposure),
                "label_kind": label_kind,
                "measurement": measurement,
                "unit": "percent",
                "evidence_role": evidence,
                "notes": first(row, "hold_reason", "calibration_eligibility", "record_status"),
                "input_path": path.as_posix(),
                **rights(source_id),
            }


def cycle_threshold_rows(root: Path) -> Iterator[Row]:
    path = NEXT / "weak-evidence/vhh-spr-cycle-thresholds.csv"
    for row in csv_rows(root / path):
        exposure, readout = assay_conditions(row)
        exposure["minutes_per_cycle"] = float(row["seconds_per_cycle"]) / 60
        exposure["program_cycles"] = int(row["reported_experiment_cycles"])
        exposure["reported_exposure_mode"] = "alkaline_spr_cycles_with_acidic_regeneration"
        readout["assay_format"] = "immobilized_biacore_spr"
        readout["retention_threshold_pct"] = float(row["threshold_pct"])
        readout["retention_threshold_relation"] = row["threshold_relation"]
        bound = int(row["observed_cycles_bound"])
        is_censored = row["value_relation"] == ">"
        yield {
            "source_id": row["source_id"],
            "source_url": row["source_url"].split("#", 1)[0],
            "source_locator": row["source_locator"],
            "study_id": row["source_id"],
            "family_id": "anti_gfp_vhh" if row["target"] == "GFP" else "anti_egfr_vhh",
            "local_id": f"{row['curve_group_id']}:{row['denominator']}",
            "domain": "affinity",
            "task_id": row["endpoint"],
            "construct_name": row["construct_label"],
            "sequence_status": "unknown",
            "chains": [],
            "construct_metadata": {"sequence_status_upstream": row["sequence_verification_status"]},
            "exposure": exposure,
            "readout": readout,
            "protocol_steps": [*steps_for(exposure), {"step": "acid_regeneration"}],
            "label_kind": "right_censored" if is_censored else "point",
            "measurement": {
                "value": None if is_censored else bound,
                "lower": bound if is_censored else None,
                "upper": None,
                "lower_inclusive": False if is_censored else None,
                "pre": None,
                "post": None,
                "denominator": row["denominator"],
                "evidence_url": row["source_url"],
            },
            "unit": "cycles",
            "evidence_role": "auxiliary",
            "input_path": path.as_posix(),
            **rights(row["source_id"]),
        }


def nanoclamp_groups(root: Path) -> Iterator[Row]:
    import duckdb

    with duckdb.connect(str(root / BASE), read_only=True) as db:
        cursor = db.execute(
            """
            SELECT c.scaffold, c.assay_format, c.target, c.naoh_m, c.minutes_per_cycle,
                   c.cycles, c.source_family, c.url, m.source_record
            FROM measurement_catalog AS c
            JOIN measurements AS m USING (measurement_id)
            WHERE c.source_id = 'nanoCLAMP_jbc_2023_fig9'
            QUALIFY row_number() OVER (PARTITION BY c.scaffold ORDER BY c.measurement_id) = 1
            ORDER BY c.scaffold
            """
        )
        keys = [d[0] for d in cursor.description]
        for values in cursor.fetchall():
            row = dict(zip(keys, values, strict=True))
            bounds = json.loads(row["source_record"])["reported_group_retention_bounds_pct"]
            row["endpoint"] = "resin_eluate_fluorescence"
            exposure, readout = assay_conditions(row)
            yield {
                "source_id": "10.1016/j.jbc.2023.104910",
                "source_url": row["url"],
                "source_locator": "Figure 9 and reported class-level results",
                "study_id": row["source_family"],
                "family_id": FAMILIES["nanoCLAMP"],
                "local_id": f"nanoclamp:{row['scaffold'].split()[-1]}:group",
                "domain": "affinity",
                "task_id": row["endpoint"],
                "construct_name": row["scaffold"],
                "sequence_status": "unknown",
                "chains": [],
                "exposure": exposure,
                "readout": readout,
                "label_kind": "interval" if bounds["upper"] is not None else "right_censored",
                "measurement": {
                    "value": None,
                    "lower": bounds["lower"],
                    "upper": bounds["upper"],
                    "lower_inclusive": True,
                    "pre": None,
                    "post": None,
                    "denominator": "conflicting_load_or_initial_eluate_fluorescence",
                    "interval_type": "approximate_group_summary" if bounds["approximately"] else "group_summary",
                },
                "unit": "percent",
                "evidence_role": "conflict",
                "input_path": BASE.as_posix(),
                "redistribution": "reviewed",
                "terms_url": CC_BY,
                "rights_basis": "CC BY 4.0, Suderman et al. (2023). Adapted class-level results.",
            }


def iter_affinity(root: Path) -> Iterator[Row]:
    """Yield one canonical observation or an explicitly marked audit record."""
    yield from base_rows(root)
    yield from external_rows(root)
    yield from cycle_threshold_rows(root)
    yield from nanoclamp_groups(root)
