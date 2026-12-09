"""Expose verified public residual-activity catalog rows as measured evidence cases."""

import csv
import json
import math
import sqlite3
from collections import defaultdict
from contextlib import closing
from hashlib import sha256
from io import StringIO

ROLE = "public_retrospective_validation"
TASK = "enzyme_residual_activity_after_alkali"
SEQUENCE_STATUS = "reference_only"


def catalog_rows(path):
    with closing(sqlite3.connect(path.as_uri() + "?mode=ro", uri=True)) as connection:
        connection.row_factory = sqlite3.Row
        kind = connection.execute(
            "SELECT type FROM sqlite_master WHERE name = 'supplemental_reference_evidence'"
        ).fetchone()
        if kind is None or kind["type"] != "table":
            raise ValueError("Expected a training catalog with supplemental_reference_evidence")
        return connection.execute(
            """SELECT * FROM supplemental_reference_evidence
               WHERE json_extract(native_record_json, '$.evidence_role') = ?
               ORDER BY record_id""",
            (ROLE,),
        ).fetchall()


def checked_bytes(path, expected, checked):
    if path not in checked:
        content = path.read_bytes()
        checked[path] = (sha256(content).hexdigest(), content)
    fingerprint, content = checked[path]
    if fingerprint != expected:
        raise ValueError(f"Catalog source checksum mismatch for {path}")
    return content


def checked_csv(path, expected, checked, tables):
    content = checked_bytes(path, expected, checked)
    if path not in tables:
        reader = csv.DictReader(StringIO(content.decode("utf-8-sig"), newline=""), strict=True)
        headers = reader.fieldnames or []
        rows = list(reader)
        if (
            not headers
            or len(headers) != len(set(headers))
            or any(None in row or None in row.values() for row in rows)
        ):
            raise ValueError(f"Malformed catalog CSV at {path}")
        tables[path] = rows
    return tables[path]


def source_path(root, reference):
    path = (root / reference).resolve()
    if not path.is_relative_to(root):
        raise ValueError(f"Catalog source path escapes its reference directory: {reference}")
    return path


def residual_case(stored, registration, sequence):
    case_id = stored["record_id"]
    locator = registration["source_locator"]
    lower, upper = (float(registration[side]) for side in ("lower", "upper"))
    conditions = {
        "condition_id": case_id,
        "ph": float(registration["exposure_ph"]),
        "temperature_c": float(registration["exposure_temperature_c"]),
        "duration_h": float(registration["exposure_hours"]),
        "buffer": registration["exposure_buffer"],
        "buffer_molar": float(registration["exposure_buffer_molar"]),
    }
    if (
        any(
            not math.isfinite(n)
            for n in (
                lower,
                upper,
                conditions["ph"],
                conditions["temperature_c"],
                conditions["duration_h"],
                conditions["buffer_molar"],
            )
        )
        or not 0 <= lower <= upper
        or (lower, upper) != (stored["lower"], stored["upper"])
        or conditions["duration_h"] <= 0
        or conditions["buffer_molar"] <= 0
        or not conditions["buffer"].strip()
        or not locator.strip()
    ):
        raise ValueError(f"Invalid residual activity measurements for {case_id}")
    provenance = json.loads(registration["provenance_json"])
    retest = json.loads(registration["readout_protocol_json"])
    if (
        not isinstance(retest, dict)
        or not retest
        or provenance.get("readout_protocol") != retest
        or provenance.get("source") != f"https://doi.org/{registration['study_id']}"
        or provenance.get("ph_panel_id") != registration["assay_series_id"]
        or provenance.get("source_locator", locator) != locator
        or provenance.get("source_observation_id", case_id) != case_id
    ):
        raise ValueError(f"Catalog record and primary source provenance disagree for {case_id}")
    return {
        "case_id": case_id,
        "construct_id": registration["reference_construct"],
        "sequence": sequence,
        "sequence_match_scope": SEQUENCE_STATUS,
        "conditions": conditions,
        "include_total": True,
        "endpoints": [
            {
                "axis": "function_binding_or_activity",
                "endpoint_id": TASK,
                "unit": "percent",
                "reference": registration["denominator"],
                "condition_id": case_id,
                "measurement_kind": "retained_fraction",
                "observation_bounds": {"lower": lower, "upper": upper},
                "calibration_status": "measured",
                "support_status": "supported",
                "evidence_tier": stored["evidence_tier"],
                "provenance": {
                    **provenance,
                    "assay_protocol": provenance.get("assay_protocol")
                    or retest.get("assay_format")
                    or locator,
                    "source_locator": locator,
                    "source_observation_id": case_id,
                    "sequence_status": SEQUENCE_STATUS,
                    "reference_sequence_sha256": registration["reference_sequence_sha256"],
                    "catalog_source_sha256": stored["source_sha256"],
                    "reading_table_sha256": registration["reading_table_sha256"],
                    "reference_chain_table_sha256": registration["reference_chain_table_sha256"],
                    "evidence_role": ROLE,
                    "strict_training_eligible": False,
                    "strict_final_validation_eligible": False,
                },
            }
        ],
    }


def load_reference_catalog(path):
    """Return measured cases plus a fingerprint and the source paths they depend on."""
    path = path.resolve()
    checked, tables = {}, {}
    registered = defaultdict(set)
    cases = []
    for stored in catalog_rows(path):
        record_id = stored["record_id"]
        source = (path.parent / stored["source_file"]).resolve()
        if source.suffix.casefold() != ".csv":
            raise ValueError(f"Expected a public reference CSV for {record_id}")
        registration = json.loads(stored["native_record_json"])
        matches = [
            row
            for row in checked_csv(source, stored["source_sha256"], checked, tables)
            if row["record_id"] == record_id
        ]
        identity = (
            "record_id",
            "endpoint",
            "unit",
            "label_kind",
            "evidence_tier",
            "source_locator",
        )
        if (
            matches != [registration]
            or any(stored[key] != registration[key] for key in identity)
            or (
                stored["subendpoint"],
                stored["endpoint"],
                stored["unit"],
                stored["label_kind"],
                stored["evidence_tier"],
                stored["value"],
            )
            != ("F-enzyme", TASK, "percent", "interval", "B_reference_construct", None)
            or registration["dimension"] != stored["subendpoint"]
            or registration["denominator"] != "same_construct_untreated"
            or registration["sequence_status"] != SEQUENCE_STATUS
            or registration["strict_training_eligible"] != "false"
            or registration["strict_final_validation_eligible"] != "false"
        ):
            raise ValueError(
                f"Catalog row differs from the registered public reference: {record_id}"
            )
        # Evidence CSVs live in reference-catalog/ beside source-review/.
        root = source.parent.parent
        reading = source_path(root, registration["reading_table"])
        checked_bytes(reading, registration["reading_table_sha256"], checked)
        chains = source_path(root, registration["reference_chain_table"])
        matches = [
            row
            for row in checked_csv(
                chains, registration["reference_chain_table_sha256"], checked, tables
            )
            if row["construct_id"] == registration["reference_construct"]
        ]
        if len(matches) != 1:
            raise ValueError(f"Expected a single published reference chain for {record_id}")
        (chain,) = matches
        sequence = chain["sequence"]
        fingerprint = registration["reference_sequence_sha256"]
        if (
            chain["sequence_sha256"] != fingerprint
            or sha256(sequence.encode("ascii")).hexdigest() != fingerprint
        ):
            raise ValueError(f"Reference sequence checksum mismatch for {record_id}")
        cases.append(residual_case(stored, registration, sequence))
        registered[source].add(record_id)
    for source, ids in registered.items():
        expected = {row["record_id"] for row in tables[source] if row.get("evidence_role") == ROLE}
        if ids != expected:
            raise ValueError(f"Missing public reference rows from {source}")
    if not cases:
        raise ValueError("The catalog contains no registered public residual activity references")
    fingerprint = sha256(
        json.dumps(cases, sort_keys=True, allow_nan=False).encode("utf-8")
    ).hexdigest()
    return cases, fingerprint, {path, *checked}


def output_overlaps_inputs(outputs, inputs):
    for output in outputs:
        resolved = output.resolve()
        if resolved in inputs or any(
            resolved.exists() and path.exists() and resolved.samefile(path) for path in inputs
        ):
            return True
    return False
