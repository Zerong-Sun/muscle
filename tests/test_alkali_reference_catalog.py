"""Verify that catalog evidence remains a scoped read-only query input."""

import csv
import json
import sqlite3
from contextlib import closing
from hashlib import sha256
from importlib import import_module
from pathlib import Path

import pytest


def write_csv(path, rows):
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


@pytest.fixture
def fixture_catalog(monkeypatch, tmp_path):
    scripts = Path(__file__).resolve().parents[1] / "datasets/alkaliprotein"
    monkeypatch.syspath_prepend(str(scripts))
    build = import_module("build_training_database")
    reader = import_module("reference_evidence_catalog")
    risk = import_module("alkali_risk_score")
    sequence = "ACDENGKTLMRSVFY"
    fingerprint = sha256(sequence.encode("ascii")).hexdigest()
    source = tmp_path / "source-review"
    source.mkdir()
    readings = source / "reading.tsv"
    readings.write_text("ph\tlower\tupper\n9\t89\t91\n10\t42\t44\n", encoding="utf-8")
    chains = source / "chains.csv"
    write_csv(
        chains,
        [{"construct_id": "reported-insert", "sequence_sha256": fingerprint, "sequence": sequence}],
    )
    exports = tmp_path / "reference-catalog"
    exports.mkdir()
    registration = exports / "registered.csv"
    retest = {"assay_format": "fixed retest", "ph": 6.0}
    source_url = "https://doi.org/10.0/test-reference"
    write_csv(
        registration,
        [
            {
                "record_id": f"figure-point-{ph}",
                "dimension": "F-enzyme",
                "endpoint": reader.TASK,
                "unit": "percent",
                "label_kind": "interval",
                "value": "",
                "lower": lower,
                "upper": upper,
                "evidence_tier": "B_reference_construct",
                "evidence_role": reader.ROLE,
                "reference_construct": "reported-insert",
                "sequence_status": "reference_only",
                "study_id": "10.0/test-reference",
                "source_locator": "Figure 1",
                "assay_series_id": "published-series",
                "denominator": "same_construct_untreated",
                "exposure_ph": ph,
                "exposure_temperature_c": 30,
                "exposure_hours": 1,
                "exposure_buffer": "glycine-NaOH",
                "exposure_buffer_molar": 0.05,
                "readout_protocol_json": json.dumps(retest),
                "provenance_json": json.dumps(
                    {
                        "source": source_url,
                        "ph_panel_id": "published-series",
                        "readout_protocol": retest,
                    }
                ),
                "reference_sequence_sha256": fingerprint,
                "reference_chain_table": "source-review/chains.csv",
                "reference_chain_table_sha256": sha256(chains.read_bytes()).hexdigest(),
                "reading_table": "source-review/reading.tsv",
                "reading_table_sha256": sha256(readings.read_bytes()).hexdigest(),
                "strict_training_eligible": "false",
                "strict_final_validation_eligible": "false",
            }
            for ph, lower, upper in ((9, 89, 91), (10, 42, 44))
        ],
    )
    database = tmp_path / "training.sqlite"
    with closing(sqlite3.connect(database)) as db:
        build.add_reference_tables(db, [registration], database)
        db.commit()
    return database, reader, risk, registration


def test_catalog_query_marks_reference_scope_and_uses_exact_exposure(fixture_catalog):
    database, reader, risk, registration = fixture_catalog
    start = database.read_bytes()
    evidence, fingerprint, inputs = reader.load_reference_catalog(database)
    assert len(evidence) == 2 and registration in inputs
    assert database.read_bytes() == start
    assert reader.load_reference_catalog(database)[1] == fingerprint
    assert reader.output_overlaps_inputs([registration], inputs)
    point = next(case for case in evidence if case["case_id"] == "figure-point-9")
    conditions = dict(point["conditions"])
    conditions["buffer_concentration_molar"] = conditions.pop("buffer_molar")
    request = {
        "construct_id": point["construct_id"],
        "sequence": point["sequence"],
        "conditions": conditions,
    }
    references = risk.evidence_references(evidence)
    result = risk.evidence_lookup(request, references)
    (hit,) = result["matching_source_reports"]
    report = hit["source_report"]
    assert hit["evidence_case_id"] == "figure-point-9"
    assert report["sequence_match_scope"] == hit["sequence_match_scope"] == "reference_only"
    assert report["endpoints"][0]["evidence_tier"] == "B_reference_construct"
    assert report["indices"]["function"]["negative_score_bounds"]["upper"] == pytest.approx(-9)
    assert report["indices"]["physicochemical"]["negative_score"] is None
    assert report["indices"]["total"]["negative_score"] is None
    conditions["buffer_concentration_molar"] = 0.1
    assert risk.evidence_lookup(request, references)["status"] == "conditions_not_matched"


def test_catalog_detects_a_missing_registered_record(fixture_catalog):
    database, reader, _, _ = fixture_catalog
    with closing(sqlite3.connect(database)) as db:
        db.execute("DELETE FROM supplemental_reference_evidence WHERE record_id = 'figure-point-9'")
        db.commit()
    with pytest.raises(ValueError, match="Missing public reference rows"):
        reader.load_reference_catalog(database)


def test_catalog_measured_profile_respects_a_selected_record(fixture_catalog):
    pytest.importorskip("numpy")
    profile = import_module("ph_tolerance_profile")
    database, reader, _, _ = fixture_catalog
    evidence, _, _ = reader.load_reference_catalog(database)
    source = evidence[0]
    row = source["endpoints"][0]
    assay = row["provenance"]
    query = {
        "case_id": "all-registered-points",
        "construct_id": source["construct_id"],
        "sequence": source["sequence"],
        "source": assay["source"],
        "ph_panel_id": assay["ph_panel_id"],
        "conditions": {
            key: value
            for key, value in source["conditions"].items()
            if key not in {"ph", "condition_id"}
        },
        "ph_values": [9, 10],
        "endpoint_thresholds": [
            {
                **{key: row[key] for key in profile.MEASURED_ENDPOINT_FIELDS},
                "name": "50% residual activity",
                "assay_protocol": assay["assay_protocol"],
                "limit": "minimum",
                "threshold": 50,
            }
        ],
    }
    queries = [
        query,
        {**query, "case_id": "one-source", "evidence_case_id": "figure-point-9"},
        {**query, "case_id": "missing-source", "evidence_case_id": "unknown-record"},
    ]
    report, _ = profile.observed_profile_batch(queries, evidence)
    full, single, missing = report["profiles"]
    assert full["sequence_match_scope"] == single["sequence_match_scope"] == "reference_only"
    assert full["endpoints"][0]["observed_brackets_ph"] == [[9, 10]]
    assert single["endpoints"][0]["observed_brackets_ph"] == []
    assert [point["ph"] for point in single["endpoints"][0]["observed_grid"]] == [9]
    assert single["endpoints"][0]["grid_evidence"]["status"] == "all_evaluated_meet"
    assert single["endpoints"][0]["grid_evidence"]["requested_ph_without_evaluation"] == [10]
    assert missing["endpoints"][0]["observed_grid"] == []
    assert missing["endpoints"][0]["grid_evidence"]["status"] == "no_evaluated_points"
