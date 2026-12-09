"""Check that preparing auxiliary data preserves source partitions and guards exact overlaps."""

import csv
import json
import sqlite3
from hashlib import md5, sha256
from importlib import import_module
from pathlib import Path


def test_phopt_keeps_but_excludes_cross_partition_sequence_groups(monkeypatch, tmp_path):
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "datasets/alkaliprotein"))
    phopt = import_module("prepare_ephod_phopt")
    source = tmp_path / "pHopt_data.csv"
    with source.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, lineterminator="\n")
        writer.writerow(phopt.SOURCE_COLUMNS)
        writer.writerows(
            (
                (1, "A1", "Species", "1.1.1.1", "0.25", "8.5", "Training", "", "ACD"),
                (2, "A2", "Species", "1.1.1.1", "0.5", "9.0", "Testing", "False", "ACD"),
                (3, "A3", "Species", "1.1.1.1", "1.0", "7.0", "Training", "", "EFG"),
                (4, "A4", "Species", "1.1.1.1", "1.0", "6.5", "Validation", "", "HIK"),
            )
        )
    monkeypatch.setattr(phopt, "MD5", md5(source.read_bytes(), usedforsecurity=False).hexdigest())
    fixture_partitions = {"training": 2, "testing": 1, "validation": 1}
    monkeypatch.setattr(phopt, "EXPECTED_PARTITIONS", fixture_partitions)
    output = tmp_path / "auxiliary"
    manifest = phopt.prepare(source, output)
    with (output / "phopt.csv").open(newline="", encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle))

    assert [row["source_row"] for row in rows] == ["1", "2", "3", "4"]
    official = ["Training", "Testing", "Training", "Validation"]
    assert [row["official_split"] for row in rows] == official
    assert [row["fit_split"] for row in rows] == ["excluded", "excluded", "training", "validation"]
    assert rows[0]["sequence_sha256"] == rows[1]["sequence_sha256"]
    assert rows[1]["phopt"] == "9.0"
    assert manifest["cross_split_exact_sequences"] == 1
    assert manifest["fit_split_rows"] == {"excluded": 2, "training": 1, "validation": 1}


def test_processed_phenv_keeps_official_ids_and_sequence_hashes(monkeypatch, tmp_path):
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "datasets/alkaliprotein"))
    phenv = import_module("register_ephod_phenv")
    source = tmp_path / "pHenv_data.csv"
    rows = (
        (1, "WP_1", "Acidipila dinghuensis", "1.5", "4.25", "Training", "ACDE"),
        (2, "WP_2", "Pedobacter indicus", "0.5", "6.5", "Validation", "FGHI"),
    )
    with source.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, lineterminator="\n")
        writer.writerow(phenv.COLUMNS)
        writer.writerows(rows)
    digest = md5(source.read_bytes(), usedforsecurity=False).hexdigest()
    monkeypatch.setattr(phenv, "RELEASE_MD5", digest)
    monkeypatch.setattr(phenv, "README_COUNTS", {"training": 1, "validation": 1})
    database = tmp_path / "phenv.sqlite"
    with sqlite3.connect(database) as connection:
        assert phenv.add_processed_phenv(connection, source) == 2
        stored = list(connection.execute("SELECT * FROM ephod_phenv ORDER BY source_row"))
    assert stored[0][0:6] == (1, "WP_1", "Acidipila dinghuensis", 1.5, 4.25, "training")
    assert stored[0][6] == 4
    assert stored[0][7] == sha256(b"ACDE").hexdigest()
    assert stored[1][5] == "validation"


def test_physchem_view_maps_experiment_labels_without_making_them_trainable(monkeypatch, tmp_path):
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "datasets/alkaliprotein"))
    build = import_module("build_training_database")
    database = tmp_path / "physchem.sqlite"
    with sqlite3.connect(database) as connection:
        connection.executescript("""
            CREATE TABLE observations (
                observation_id TEXT, study_id TEXT, domain TEXT, task_id TEXT, unit TEXT,
                label_kind TEXT, value REAL, lower REAL, upper REAL, evidence_role TEXT,
                construct_id TEXT, exposure_id TEXT, source_locator TEXT
            );
            CREATE TABLE frozen_observations (
                observation_id TEXT, sequence_status TEXT, model_eligible INTEGER
            );
            CREATE TABLE exposures (exposure_id TEXT, ph REAL, duration_h REAL);
            CREATE TABLE supplemental_reference_evidence (
                record_id TEXT, subendpoint TEXT, endpoint TEXT, unit TEXT, label_kind TEXT,
                value REAL, lower REAL, upper REAL, source_locator TEXT, native_record_json TEXT
            );
        """)
        connection.execute(
            "INSERT INTO observations VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)",
            ("ob-thermal", "study-a", "physical", "thermal_shift", "degC", "point", 2.5, None, None,
             "direct", "construct-a", "ex-1", "Table 1"),
        )
        connection.execute(
            "INSERT INTO frozen_observations VALUES ('ob-thermal', 'verified_complete', 1)"
        )
        connection.execute("INSERT INTO exposures VALUES ('ex-1', 12.0, 1.0)")
        connection.execute(
            """INSERT INTO supplemental_reference_evidence VALUES
               (?, 'P-assembly', 'steady_state_fluorescence_anisotropy', 'dimensionless',
                'figure_reading_interval', NULL, 0.10, 0.12, 'Fig. 2b', ?)""",
            (
                "hewl-anisotropy",
                json.dumps(
                    {"study_id": "10.1/hewl", "exposure_ph": "12.2", "exposure_hours": ""}
                ),
            ),
        )
        connection.execute(
            """INSERT INTO supplemental_reference_evidence VALUES
               (?, 'F-enzyme', 'enzyme_residual_activity_after_alkali', 'percent',
                'interval', NULL, 80, 84, 'Figure 3', '{}')""",
            ("residual-activity",),
        )
        view = build.VIEWS[build.VIEWS.index("CREATE VIEW physchem_experiments") :]
        connection.executescript(view)
        stored = {
            row[0]: row
            for row in connection.execute(
                """SELECT record_id, domain, canonical_label_kind, label_processing,
                          strict_training_eligible, exposure_ph, exposure_duration_h
                   FROM physchem_experiments"""
            )
        }
    assert set(stored) == {"ob-thermal", "hewl-anisotropy"}
    assert stored["ob-thermal"][1:] == ("physical", "point", "as_recorded", 1, 12.0, 1.0)
    assert stored["hewl-anisotropy"][1:5] == ("physical", "interval", "mapped_interval", 0)
    assert stored["hewl-anisotropy"][5] == 12.2
    assert stored["hewl-anisotropy"][6] is None
