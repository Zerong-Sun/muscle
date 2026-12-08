"""Import source-numbered antibody chemical observations for local evidence review."""

import csv
from io import TextIOWrapper
from pathlib import Path
from typing import Iterator
from zipfile import ZipFile

EXPANSION_PATH = Path("outputs/alkaliprotein/source-inputs/alkali_data_expansion_package.zip")
ROOT = "alkali_data_expansion/chemical/"
LU_DOI = "10.1080/19420862.2018.1548233"
YAN_DOI = "10.1080/19420862.2018.1478646"
LU_TERMS = "https://creativecommons.org/licenses/by-nc-nd/4.0/"

# Keep the ordinary human therapeutic panel, with no chain or peptide sequences.
# The source also includes an antibody directed at a bacterial antigen.
LU_EXCLUDED = {"panobacumab"}


def _read(package, name):
    with TextIOWrapper(package.open(ROOT + name), encoding="utf-8-sig", newline="") as handle:
        yield from csv.DictReader(handle)


def _basis(doi, row, name, locator, task):
    return {
        "domain": "chemical",
        "source_id": doi,
        "source_url": f"https://doi.org/{doi}",
        "study_id": doi,
        "source_locator": locator,
        "local_id": row["record_id"],
        "family_id": "therapeutic_IgG",
        "construct_name": name,
        "sequence_status": "unknown",
        "chains": [],
        "task_id": task,
        "unit": row["unit"],
        "input_path": EXPANSION_PATH.as_posix(),
        "evidence_role": "auxiliary",
        "redistribution": "unresolved",
    }


def _lu(package):
    rows = (
        *_read(package, "lu2019_high_pH_chemical_numeric.csv"),
        *_read(package, "lu2019_explicit_censored_high_pH.csv"),
    )
    for row in rows:
        if row["mab"].casefold() in LU_EXCLUDED:
            continue
        is_censored = row["target_kind"] == "left_censored"
        if not is_censored and row["target_kind"] != "point":
            raise ValueError(f"Unrecognized Lu label kind: {row['target_kind']}")
        locator = (
            "Results and Supplementary Figure S4"
            if is_censored else f"Supplementary Table {row['source_table']}, reference {row['record_id']}"
        )
        endpoint = row["endpoint"]
        position = row.get("source_numbered_position") or None
        ambiguous = row.get("assignment_ambiguous") == "True"
        sample_name = row["construct_id"]
        yield {
            **_basis(LU_DOI, row, sample_name, locator, f"igg_chemical_delta_{endpoint}"),
            "label_kind": row["target_kind"],
            "exposure": {
                "ph": float(row["pH"]), "temperature_c": float(row["temperature_C"]),
                "duration_h": float(row["duration_h"]), "sample_state": row.get("sample_state"),
                "buffer": row.get("buffer"),
                "protein_concentration_mg_ml": (
                    float(row["protein_concentration_mg_ml"]) if row.get("protein_concentration_mg_ml") else None
                ),
            },
            "readout": {"assay": row.get("readout_protocol") or "LC-MS/MS peptide mapping"},
            "measurement": {
                **({"upper": float(row["upper_bound"]), "upper_inclusive": row["bound_inclusive"] == "True"}
                   if is_censored else {"value": float(row["target_value"])}),
                "denominator": row["normalization"],
                "assignment_ambiguous": ambiguous,
            },
            "site_measurements": [{
                "chain_role": row.get("chain") or None,
                "region": row.get("region") or None,
                "reported_position": position,
                "position_numbering": "source_modified_Kabat_Chothia" if position else None,
                "assignment_ambiguous": ambiguous,
                "endpoint": endpoint,
                "scope": row.get("target_scope") or "site",
            }],
            "terms_url": LU_TERMS,
            "rights_basis": "Publisher version marked CC BY-NC-ND. Adapted table retained for local review.",
        }


def _yan(package):
    for row in _read(package, "yan2018_high_pH_deamidation_timepoints.csv"):
        baseline = row["is_unstressed_control"] == "True"
        yield {
            **_basis(
                YAN_DOI, row, row["construct_id"],
                f"Supplementary Table {row['source_table']}, row {row['source_row']}",
                "igg_site_absolute_deamidated_fraction",
            ),
            "label_kind": "point",
            "exposure": {
                # A zero-day baseline is untreated. Store assay-axis stress conditions separately.
                "ph": None if baseline else float(row["pH"]),
                "temperature_c": None if baseline else float(row["temperature_C"]),
                "duration_h": float(row["duration_h"]),
                "control": baseline,
                "panel_ph": float(row["pH"]),
                "panel_temperature_c": float(row["temperature_C"]),
                "buffer": None if baseline else row["buffer"],
                "sample_state": row["sample_state"],
            },
            "readout": {"assay": row["readout_protocol"]},
            "measurement": {
                "value": float(row["target_value"]),
                "denominator": row["normalization"],
                "unstressed_control_percent": float(row["unstressed_control_percent"]),
                "derived_stress_minus_control_pp": float(row["derived_stress_minus_control_pp"]),
            },
            "site_measurements": [{
                "reported_site": row["site_label"], "scope": row["site_assignment"],
                "endpoint": row["endpoint"],
            }],
            "rights_basis": "Adapted supplement review pending. Source leaves assayed constructs anonymized.",
        }


def iter_chemical(root: Path) -> Iterator[dict]:
    """Read the checked attachment. No workbook sequences or motifs are emitted."""
    with ZipFile(root / EXPANSION_PATH) as package:
        yield from _lu(package)
        yield from _yan(package)
