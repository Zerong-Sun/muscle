"""These tests require only a temporary synthetic DuckDB, never the private v11 snapshot."""

from hashlib import sha256

import duckdb
import pyarrow.parquet as pq
import pytest

from molecular_dynamics.database.frontier.a2.v1 import experiment

SEQUENCE = "TESTONLYDUMMY"


@pytest.fixture()
def files(tmp_path):
    db = tmp_path / "example.duckdb"
    with duckdb.connect(str(db)) as conn:
        conn.execute(
            """
            CREATE TABLE assays AS SELECT
                'id1' observation_id, 'study' study_id, 'https://example.org' source_url,
                'figure' source_locator, 'unresolved' rights_basis, 'g' group_id, 'f' family_id,
                'parent' parent_id, 'c' construct_id, 'b' batch_id, 'e' exposure_id,
                'r' readout_id, 't' task_id, NULL::DOUBLE ph, 20::DOUBLE temperature_c,
                5::DOUBLE duration_h, NULL::DOUBLE pressure_mpa, 'percent' unit, 'd' denominator,
                50::DOUBLE AS "lower", NULL::DOUBLE AS "upper", NULL::VARCHAR md_run_id,
                NULL::DOUBLE md_contact_fraction, ? AS sequence, 'private' AS extra_field
        """,
            [SEQUENCE],
        )
        conn.execute("""
            CREATE TABLE v11_md_observations AS SELECT
                'PMC1' pmcid, 'p1' body_source, 'sample' material, '320' simulation_K,
                '47' nominal_assay_C, '50' duration_ns, 'Rg' endpoint,
                'Å' unit, '20' AS "value", '1' reported_plus_minus,
                'Table 1' assay_source, 'not_run_linked' status
        """)
    return db, tmp_path / "export"


def test_private_two_table_snapshot(files):
    db, out = files
    original = sha256(db.read_bytes()).hexdigest()
    audit = experiment.export(db, out)
    assert audit["input_sha256"] == original == sha256(db.read_bytes()).hexdigest()
    assert audit["assays"] == audit["sequence_hashes"] == audit["not_run_linked"] == 1
    assert audit["md_run_ids"] == audit["md_contact_fractions"] == 0
    assert audit["unresolved_rights"] == 1
    assert audit == experiment.verify(db, out) == experiment.export(db, out)
    for path in out.iterdir():
        assert path.stat().st_mode & 0o777 == 0o400
        assert SEQUENCE.encode() not in path.read_bytes()
    (assay,) = pq.read_table(out / "assays.parquet").to_pylist()
    (paper,) = pq.read_table(out / "v11_md_observations.parquet").to_pylist()
    assert "sequence" not in assay and "extra_field" not in assay
    assert assay["sequence_hash"] == sha256(SEQUENCE.encode()).hexdigest()
    assert assay["ph_missing"] and assay["upper"] is None
    assert not assay["temperature_missing"] and assay["temperature_c"] == 20
    assert paper["unit"] == "Å" and paper["simulation_K"] == "320"
    assert paper["nominal_assay_C"] == "47" and paper["assay_source"] == "Table 1"
    assert paper["sequence_hash"] is paper["md_run_id"] is None
    assert not assay["dynamic_join_allowed"] and not paper["dynamic_join_allowed"]


@pytest.mark.parametrize(
    "change",
    [
        "UPDATE assays SET md_run_id = 'unverified'",
        "UPDATE assays SET md_contact_fraction = 0",
        "UPDATE assays SET source_locator = sequence",
        "UPDATE v11_md_observations SET status = 'linked'",
        "UPDATE v11_md_observations SET unit = NULL",
        "ALTER TABLE v11_md_observations ADD COLUMN md_run_id VARCHAR",
        "INSERT INTO assays SELECT * FROM assays",
    ],
)
def test_reject_unreviewed_evidence(files, change):
    db, out = files
    with duckdb.connect(str(db)) as conn:
        conn.execute(change)
    with pytest.raises(ValueError):
        experiment.export(db, out)
    assert not out.exists()


def test_do_not_replace_mismatched_snapshot(files):
    db, out = files
    experiment.export(db, out)
    path = out / "assays.parquet"
    original = path.read_bytes()
    path.chmod(0o600)
    with pytest.raises(ValueError, match="read-only"):
        experiment.verify(db, out)
    path.chmod(0o400)
    with duckdb.connect(str(db)) as conn:
        conn.execute("UPDATE assays SET temperature_c=30")
    with pytest.raises(ValueError, match="Source mismatch"):
        experiment.export(db, out)
    assert path.read_bytes() == original
