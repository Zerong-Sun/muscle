"""Build the local SQLite training catalog from verified, read-only inputs.

Use frozen_labels and frozen_split_manifest to reproduce the current assay
cohort. Use ephod_phopt and ephod_phenv for the separate EpHod tasks. Physical
and chemical experiments are exposed by physchem_experiments, including
supplemental reference readings that stay outside strict training.
"""

import argparse
import csv
import json
import sqlite3
from collections import Counter, defaultdict
from contextlib import closing
from hashlib import sha256
from io import StringIO
from os.path import relpath
from pathlib import Path
from tempfile import TemporaryDirectory

from build_dataset import AMINO_ACIDS, TABLES, canonical, digest
from mac_training_phenv_audit import README_COUNTS, RELEASE_MD5
from prepare_ephod_phopt import COLUMNS as PHOPT_COLUMNS
from register_ephod_phenv import add_processed_phenv
from verify_dataset import FOREIGN_KEYS, PRIMARY_KEYS, require, verify

ROOT = Path(__file__).resolve().parents[2]
WORK = ROOT / "outputs/alkali-mac-training"
SNAPSHOT = ROOT / "outputs/alkaliprotein/local-v0.6.2-sequence-review"
FROZEN_KEYS = {
    "constructs": ("construct_id",),
    "observations": ("observation_id",),
    "source_groups": ("observation_id",),
    "split_manifest": ("protocol", "fold_id", "observation_id"),
    "feature_manifest": (),
    "endpoint_dictionary": ("task_id", "domain", "unit"),
    "homology_edges": ("left_hash", "right_hash"),
    "pfam_hits": ("chain_sha256", "profile", "sequence_start_1based", "sequence_end_1based"),
    "pfam_domain_links": ("profile", "left_group", "right_group"),
    "observations_sequence_evidence": ("observation_id",),
    "sequence_coverage_by_source": ("source_id",),
}
INTEGERS = {
    "source_row",
    "step_number",
    "site_number",
    "copy_number",
    "rows",
    "constructs",
    "studies",
    "families",
    "evidence_groups",
    "chain_count",
    "total_chain_copies",
    "source_observations",
    "eligible_observations",
    "eligible_studies",
    "eligible_constructs",
    "identity_threshold_pct",
    "independent_train_units",
    "window_count",
    "cache_index",
    "identical_residues",
    "paired_residues",
    "left_length",
    "right_length",
    "sequence_start_1based",
    "sequence_end_1based",
    "profile_start_1based",
    "profile_end_1based",
    "observations",
    "verified_complete",
    "verified_reconstructed",
    "reference_only",
    "unknown",
    "process_observation_only",
}
REALS = {
    "ph",
    "alkali_molar",
    "temperature_c",
    "duration_h",
    "value",
    "lower",
    "upper",
    "exposure_ph",
    "exposure_alkali_molar",
    "exposure_temperature_c",
    "exposure_duration_h",
    "coverage_fraction",
    "domain_bitscore",
    "phopt",
    "sample_weight",
}
BOOLEANS = {"model_eligible", "scorable", "model_feature_eligible"}


def quoted(identifier):
    return '"' + identifier.replace('"', '""') + '"'


def read_table(path, entry):
    contents = path.read_bytes()
    require(sha256(contents).hexdigest() == entry["sha256"], f"{path}: checksum mismatch")
    reader = csv.DictReader(StringIO(contents.decode("utf-8-sig"), newline=""), strict=True)
    fields = tuple(reader.fieldnames or ())
    require(fields and all(fields) and len(set(fields)) == len(fields), f"{path}: invalid header")
    rows = list(reader)
    require(
        all(None not in row and None not in row.values() for row in rows),
        f"{path}: malformed row",
    )
    require(len(rows) == entry.get("rows", len(rows)), f"{path}: wrong row count")
    return fields, rows


def add_table(connection, name, fields, rows, key=(), foreign_keys=()):
    declarations = []
    for field in fields:
        storage = (
            "INTEGER" if field in INTEGERS | BOOLEANS else "REAL" if field in REALS else "TEXT"
        )
        suffix = " NOT NULL" if field in key else ""
        declarations.append(f"{quoted(field)} {storage}{suffix}")
    if key:
        declarations.append(f"PRIMARY KEY ({', '.join(map(quoted, key))})")
    for columns, target in foreign_keys:
        identifiers = ", ".join(map(quoted, columns))
        declarations.append(
            f"FOREIGN KEY ({identifiers}) REFERENCES {quoted(target)} ({identifiers})"
        )
    connection.execute(f"CREATE TABLE {quoted(name)} ({', '.join(declarations)})")
    placeholders = ", ".join("?" for _ in fields)
    connection.executemany(
        f"INSERT INTO {quoted(name)} VALUES ({placeholders})",
        (
            tuple(
                {"true": 1, "false": 0, "": None}[row[field]]
                if field in BOOLEANS
                else row[field]
                if row[field] != "" or field in key
                else None
                for field in fields
            )
            for row in rows
        ),
    )


def load_frozen(views, manifest, tables):
    entries = {**manifest["tables"], **manifest["sequence_audit"]}
    frozen = {
        name: read_table(views / f"{name}.csv", entries[f"{name}.csv"]) for name in FROZEN_KEYS
    }
    sequence_report = views / "sequence_coverage_summary.json"
    require(
        digest(sequence_report) == entries[sequence_report.name]["sha256"],
        f"{sequence_report}: checksum mismatch",
    )
    normalized = {row["observation_id"]: row for row in tables["observations"]}
    training = frozen["observations"][1]
    require(
        len(training) == len(normalized) == manifest["observations"],
        "Frozen observation count changed",
    )
    for row in training:
        base = normalized.get(row["observation_id"])
        require(
            base is not None and all(row[field] == value for field, value in base.items()),
            f"{row['observation_id']}: frozen observation differs from normalized source",
        )
    eligible = {row["observation_id"] for row in training if row["model_eligible"] == "true"}
    require(
        len(eligible) == manifest["eligible_observations"],
        "Frozen eligible observation count changed",
    )
    require(
        all(
            row["observation_id"] in eligible
            for row in frozen["split_manifest"][1]
            if row["assignment"] in {"train", "test"}
        ),
        "A frozen fold contains an ineligible observation",
    )
    return frozen


def load_phopt(path, manifest):
    source = path.parent / manifest["source"]["path"]
    require(digest(source) == manifest["source"]["sha256"], f"{source}: checksum mismatch")
    fields, rows = read_table(path.parent / manifest["table"]["path"], manifest["table"])
    require(
        fields == PHOPT_COLUMNS and manifest["evidence_role"] == "auxiliary",
        "Unexpected pHopt schema",
    )
    require(
        Counter(row["official_split"] for row in rows) == manifest["official_split_rows"]
        and Counter(row["fit_split"] for row in rows) == manifest["fit_split_rows"],
        "pHopt partition counts differ from manifest",
    )
    partitions_by_sequence = defaultdict(set)
    for row in rows:
        sequence = row["sequence"]
        require(
            AMINO_ACIDS.fullmatch(sequence)
            and sha256(sequence.encode("ascii")).hexdigest() == row["sequence_sha256"],
            f"pHopt source row {row['source_row']}: sequence hash mismatch",
        )
        if row["fit_split"] != "excluded":
            partitions_by_sequence[row["sequence_sha256"]].add(row["fit_split"])
    require(
        len({row["sequence_sha256"] for row in rows}) == manifest["distinct_sequences"]
        and all(len(splits) == 1 for splits in partitions_by_sequence.values()),
        "pHopt sequence counts or fit splits are inconsistent",
    )
    return source, fields, rows


def check_phenv(path, manifest):
    source_info = manifest["source_file"]
    source = path.parent / source_info["path_relative_to_manifest"]
    require(
        manifest["evidence_role"] == "environmental_pH_pretraining"
        and manifest["official_split_counts"] == README_COUNTS
        and manifest["rows"] == sum(README_COUNTS.values())
        and manifest["alkali_activity_or_integrity_supervised_rows"] == 0
        and source_info["md5"] == RELEASE_MD5
        and source.stat().st_size == source_info["bytes"]
        and digest(source) == source_info["sha256"],
        "pHenv registration differs from the official local asset",
    )
    return source


VIEWS = """
CREATE INDEX observation_task ON observations(task_id, domain, unit);
CREATE INDEX observation_construct ON observations(construct_id);
CREATE INDEX chain_sequence ON chains(sequence_sha256);
CREATE INDEX auxiliary_sequence ON ephod_phopt(sequence_sha256);
CREATE INDEX phenv_sequence ON ephod_phenv(sequence_sha256);

CREATE VIEW labeled_observations AS
SELECT observation.*, snapshot.partition, snapshot.evidence_group,
       frozen.sequence_status, frozen.model_eligible, frozen.eligibility_reason
FROM observations AS observation
JOIN splits AS snapshot USING (observation_id)
JOIN frozen_observations AS frozen USING (observation_id);

CREATE VIEW frozen_labels AS
SELECT * FROM labeled_observations WHERE model_eligible = 1;

CREATE VIEW endpoint_readiness AS
SELECT observation.task_id, observation.domain, observation.unit,
       count(*) AS observations,
       count(*) FILTER (WHERE observation.label_kind <> 'qualitative') AS quantitative_observations,
       count(*) FILTER (WHERE observation.evidence_role = 'direct') AS direct_observations,
       count(*) FILTER (WHERE observation.evidence_role = 'auxiliary') AS auxiliary_observations,
       count(*) FILTER (WHERE observation.evidence_role = 'candidate') AS candidate_observations,
       count(*) FILTER (WHERE observation.evidence_role = 'conflict') AS conflicting_observations,
       count(*) FILTER (WHERE observation.sequence_status <> 'unknown') AS sequence_linked,
       count(*) FILTER (WHERE observation.model_eligible = 1) AS frozen_eligible,
       count(DISTINCT observation.study_id) FILTER
           (WHERE observation.model_eligible = 1) AS frozen_eligible_studies
FROM labeled_observations AS observation
GROUP BY observation.task_id, observation.domain, observation.unit;

CREATE VIEW endpoint_holdout_readiness AS
SELECT observation.task_id, observation.domain, observation.unit, holdout.protocol,
       holdout.identity_threshold_pct, count(DISTINCT holdout.fold_id) AS holdouts,
       count(DISTINCT holdout.fold_id) FILTER (WHERE holdout.scorable = 1) AS scorable_holdouts
FROM frozen_split_manifest AS holdout
JOIN observations AS observation USING (observation_id)
WHERE holdout.assignment = 'test'
GROUP BY observation.task_id, observation.domain, observation.unit,
         holdout.protocol, holdout.identity_threshold_pct;

CREATE VIEW integrity_readiness AS
SELECT * FROM endpoint_readiness WHERE domain IN ('physical', 'chemical');

CREATE VIEW multidomain_frozen_exposures AS
SELECT construct_id, exposure_id, count(*) AS observations,
       count(DISTINCT domain) AS domains
FROM frozen_labels
GROUP BY construct_id, exposure_id
HAVING count(DISTINCT domain) > 1;

CREATE VIEW phopt_already_in_snapshot AS
SELECT auxiliary.source_row, observation.observation_id
FROM ephod_phopt AS auxiliary
JOIN observations AS observation ON observation.local_id = 'ephod:' || auxiliary.source_row
WHERE observation.source_id = 'ephod_zenodo_14252615';

CREATE VIEW phopt_auxiliary_labels AS
SELECT *, 'enzyme_catalytic_ph_optimum' AS task_id, 'pH' AS unit, 'auxiliary' AS evidence_role
FROM ephod_phopt;

CREATE VIEW phopt_assay_exact_matches AS
SELECT auxiliary.source_row, auxiliary.sequence_sha256, chain.chain_id,
       observation.observation_id, observation.study_id, observation.task_id,
       observation.model_eligible
FROM ephod_phopt AS auxiliary
JOIN chains AS chain USING (sequence_sha256)
JOIN labeled_observations AS observation ON observation.construct_id = chain.construct_id
WHERE observation.candidate_status = 'direct_full_sequence_candidate';

CREATE VIEW phenv_auxiliary_labels AS
SELECT source_row, accession, organism, sample_weight, phenv, official_split,
       sequence_length, sequence_sha256, 'ephod_phenv' AS task_id, 'pH' AS unit,
       'environmental_pH_pretraining' AS evidence_role
FROM ephod_phenv;

CREATE VIEW phenv_assay_exact_matches AS
SELECT auxiliary.source_row, auxiliary.sequence_sha256, chain.chain_id,
       observation.observation_id, observation.study_id, observation.task_id,
       observation.model_eligible
FROM ephod_phenv AS auxiliary
JOIN chains AS chain USING (sequence_sha256)
JOIN labeled_observations AS observation ON observation.construct_id = chain.construct_id
WHERE observation.candidate_status = 'direct_full_sequence_candidate';

CREATE VIEW physchem_experiments AS
SELECT 'snapshot' AS record_origin, observation.observation_id AS record_id,
       observation.study_id, observation.domain, observation.task_id AS endpoint,
       observation.unit, observation.label_kind, observation.label_kind AS canonical_label_kind,
       'as_recorded' AS label_processing, observation.value, observation.lower, observation.upper,
       observation.evidence_role, frozen.sequence_status,
       frozen.model_eligible AS strict_training_eligible, observation.construct_id AS subject_id,
       exposure.ph AS exposure_ph, exposure.duration_h AS exposure_duration_h,
       observation.source_locator
FROM observations AS observation
JOIN frozen_observations AS frozen USING (observation_id)
JOIN exposures AS exposure USING (exposure_id)
WHERE observation.domain IN ('physical', 'chemical')
UNION ALL
SELECT 'supplemental', evidence.record_id,
       json_extract(evidence.native_record_json, '$.study_id'),
       CASE evidence.subendpoint
           WHEN 'P-assembly' THEN 'physical'
           WHEN 'P-chain' THEN 'physical'
           WHEN 'P-shape' THEN 'physical'
           WHEN 'C-site' THEN 'chemical'
       END,
       evidence.endpoint, evidence.unit, evidence.label_kind,
       CASE evidence.label_kind
           WHEN 'figure_reading_interval' THEN 'interval'
           WHEN 'reported_mean' THEN 'point'
           WHEN 'reported_approximate' THEN 'point'
           WHEN 'reported_fit' THEN 'point'
           ELSE evidence.label_kind
       END,
       CASE evidence.label_kind
           WHEN 'figure_reading_interval' THEN 'mapped_interval'
           WHEN 'reported_mean' THEN 'mapped_point'
           WHEN 'reported_approximate' THEN 'mapped_point'
           WHEN 'reported_fit' THEN 'mapped_point'
           ELSE 'as_recorded'
       END,
       evidence.value, evidence.lower, evidence.upper,
       COALESCE(
           json_extract(evidence.native_record_json, '$.evidence_role'), 'reference_experiment'
       ),
       json_extract(evidence.native_record_json, '$.sequence_status'),
       0, json_extract(evidence.native_record_json, '$.reference_construct'),
       CAST(NULLIF(json_extract(evidence.native_record_json, '$.exposure_ph'), '') AS REAL),
       CAST(NULLIF(json_extract(evidence.native_record_json, '$.exposure_hours'), '') AS REAL),
       evidence.source_locator
FROM supplemental_reference_evidence AS evidence
WHERE evidence.subendpoint IN ('P-assembly', 'P-chain', 'P-shape', 'C-site');
"""


def add_assets(connection, output, assets):
    connection.execute("""
        CREATE TABLE data_assets (
            asset_id TEXT PRIMARY KEY, role TEXT NOT NULL, rows INTEGER NOT NULL,
            manifest_path TEXT NOT NULL, manifest_sha256 TEXT NOT NULL,
            external_file TEXT, external_sha256 TEXT, manifest_json TEXT NOT NULL
        )
    """)
    connection.executemany(
        "INSERT INTO data_assets VALUES (?, ?, ?, ?, ?, ?, ?, ?)",
        (
            (
                asset_id,
                role,
                count,
                relpath(manifest_path, output.parent),
                digest(manifest_path),
                relpath(source, output.parent) if source else None,
                source_hash,
                canonical(manifest),
            )
            for asset_id, role, count, manifest_path, manifest, source, source_hash in assets
        ),
    )


def add_evidence_registry(connection, registry, frozen_manifest):
    manifest_path = registry / "manifest.json"
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    require(
        manifest["frozen_views_manifest_sha256"] == digest(frozen_manifest), "Registry view differs"
    )
    for name, keys in (
        ("endpoint_registry", ("task_id", "domain", "unit", "baseline_definition")),
        ("source_review_registry", ()),
        ("evidence_views", ("observation_id",)),
        ("source_discovery_leads", ()),
    ):
        filename = f"{name}.csv"
        fields, rows = read_table(registry / filename, manifest["tables"][filename])
        references = [(("observation_id",), "observations")] if name == "evidence_views" else []
        add_table(connection, name, fields, rows, keys, references)
    return digest(manifest_path)


def add_reference_tables(connection, paths, output):
    connection.execute("""
        CREATE TABLE supplemental_reference_evidence (
            source_file TEXT NOT NULL, source_sha256 TEXT NOT NULL, record_id TEXT PRIMARY KEY,
            subendpoint TEXT NOT NULL, endpoint TEXT NOT NULL, unit TEXT, label_kind TEXT NOT NULL,
            value REAL, lower REAL, upper REAL, evidence_tier TEXT NOT NULL,
            source_locator TEXT NOT NULL, native_record_json TEXT NOT NULL
        )
    """)
    count = 0
    for path in paths:
        expected = digest(path)
        _, rows = read_table(path, {"sha256": expected})
        for row in rows:
            tier = row["evidence_tier"]
            require(tier.startswith(("B", "C", "D")), f"{path}: outside supplemental tiers")
            require(
                row["strict_training_eligible"].casefold() == "false",
                f"{path}: direct evidence belongs in the reviewed assay dataset",
            )
            if "dimension" in row:
                axis = row["dimension"]
            else:
                require(
                    tier.startswith("D") and "cleavage" in row["endpoint"],
                    f"{path}: missing dimension",
                )
                axis = "P-chain"
            connection.execute(
                "INSERT INTO supplemental_reference_evidence "
                "VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)",
                (
                    relpath(path, output.parent),
                    expected,
                    row["record_id"],
                    axis,
                    row["endpoint"],
                    row.get("unit"),
                    row["label_kind"],
                    row.get("value") or None,
                    row.get("lower") or None,
                    row.get("upper") or None,
                    tier,
                    row["source_locator"],
                    canonical(row),
                ),
            )
            count += 1
    return count


def build(snapshot, views, phopt_manifest, phenv_manifest, output, registry=None, references=()):
    snapshot_manifest = snapshot / "manifest.json"
    frozen_manifest = views / "views_manifest.json"
    paths = (snapshot_manifest, frozen_manifest, phopt_manifest, phenv_manifest)
    main, frozen, phopt, phenv = [json.loads(path.read_text(encoding="utf-8")) for path in paths]
    require(main["scope"] == "local", "Use a local normalized snapshot for this catalog")
    require(
        digest(snapshot_manifest) == frozen["snapshot_manifest_sha256"],
        "Frozen views use a different snapshot",
    )
    tables = verify(snapshot)
    frozen_tables = load_frozen(views, frozen, tables)
    phopt_source, auxiliary_columns, auxiliary_rows = load_phopt(phopt_manifest, phopt)
    phenv_source = check_phenv(phenv_manifest, phenv)
    require(
        output.resolve() not in {path.resolve() for path in (*paths, phopt_source, phenv_source)}
        and output.parent.resolve()
        not in {
            snapshot.resolve(),
            views.resolve(),
            phopt_manifest.parent.resolve(),
            phenv_manifest.parent.resolve(),
        },
        "Choose a separate SQLite output location",
    )

    output.parent.mkdir(parents=True, exist_ok=True)
    foreign_keys = defaultdict(list)
    for table, column, target in FOREIGN_KEYS:
        foreign_keys[table].append(((column,), target))
    task_key = ("task_id", "domain", "unit")
    foreign_keys["observations"].append((task_key, "tasks"))
    normalized_names = ("tasks", "sources") + tuple(
        name for name in PRIMARY_KEYS if name not in {"tasks", "sources"}
    )
    with TemporaryDirectory(dir=output.parent, prefix=".training-db-") as stage:
        staged = Path(stage) / output.name
        with closing(sqlite3.connect(staged)) as connection:
            connection.execute("PRAGMA foreign_keys = ON")
            connection.execute("PRAGMA defer_foreign_keys = ON")
            connection.execute("BEGIN")
            for name in normalized_names:
                fields = TABLES[name].split()
                add_table(
                    connection, name, fields, tables[name], PRIMARY_KEYS[name], foreign_keys[name]
                )
            for name, key in FROZEN_KEYS.items():
                fields, rows = frozen_tables[name]
                frozen_references = (
                    [(("observation_id",), "observations")] if "observation_id" in fields else []
                )
                if "construct_id" in fields:
                    frozen_references.append((("construct_id",), "constructs"))
                if set(task_key) <= set(fields):
                    frozen_references.append((task_key, "tasks"))
                add_table(connection, f"frozen_{name}", fields, rows, key, frozen_references)
            add_table(connection, "ephod_phopt", auxiliary_columns, auxiliary_rows, ("source_row",))
            phenv_rows = add_processed_phenv(connection, phenv_source)
            add_assets(
                connection,
                output,
                (
                    (
                        "alkaliprotein_local",
                        "assay_and_integrity_evidence",
                        main["partitions"]["development"],
                        snapshot_manifest,
                        main,
                        None,
                        None,
                    ),
                    (
                        "frozen_training_views",
                        "current_assay_eligibility_and_folds",
                        frozen["eligible_observations"],
                        frozen_manifest,
                        frozen,
                        None,
                        None,
                    ),
                    (
                        "ephod_phopt",
                        phopt["evidence_role"],
                        phopt["table"]["rows"],
                        phopt_manifest,
                        phopt,
                        phopt_source,
                        phopt["source"]["sha256"],
                    ),
                    (
                        "ephod_phenv",
                        phenv["evidence_role"],
                        phenv["rows"],
                        phenv_manifest,
                        phenv,
                        phenv_source,
                        phenv["source_file"]["sha256"],
                    ),
                ),
            )
            if registry is not None:
                registry_digest = add_evidence_registry(connection, registry, frozen_manifest)
                connection.execute(
                    "CREATE TABLE catalog_provenance (key TEXT PRIMARY KEY, value TEXT)"
                )
                connection.execute(
                    "INSERT INTO catalog_provenance VALUES (?, ?)",
                    ("endpoint_registry_manifest_sha256", registry_digest),
                )
            reference_count = add_reference_tables(connection, references, output)
            connection.commit()
            connection.executescript(VIEWS)
            require(
                connection.execute("PRAGMA integrity_check").fetchall() == [("ok",)]
                and not connection.execute("PRAGMA foreign_key_check").fetchall(),
                "SQLite integrity or foreign-key check failed",
            )
            require(
                connection.execute("SELECT count(*) FROM frozen_labels").fetchone()[0]
                == frozen["eligible_observations"],
                "SQLite current cohort count differs from manifest",
            )
            require(
                connection.execute("SELECT count(*) FROM ephod_phenv").fetchone()[0] == phenv_rows
                == phenv["rows"],
                "Processed pHenv rows differ from the registered release",
            )
            snapshot_physchem = connection.execute(
                "SELECT count(*) FROM observations WHERE domain IN ('physical', 'chemical')"
            ).fetchone()[0]
            supplemental_physchem = connection.execute(
                """SELECT count(*) FROM supplemental_reference_evidence
                   WHERE subendpoint IN ('P-assembly', 'P-chain', 'P-shape', 'C-site')"""
            ).fetchone()[0]
            processed_physchem = dict(
                connection.execute(
                    """SELECT record_origin, count(*) FROM physchem_experiments
                       GROUP BY record_origin"""
                )
            )
            require(
                processed_physchem.get("snapshot", 0) == snapshot_physchem
                and processed_physchem.get("supplemental", 0) == supplemental_physchem,
                "Physicochemical experiment view dropped or duplicated a source row",
            )
            require(
                connection.execute(
                    """SELECT count(*) FROM physchem_experiments
                       WHERE label_processing = 'mapped_interval'
                         AND (lower IS NULL OR upper IS NULL OR lower > upper)
                          OR label_processing = 'mapped_point' AND value IS NULL
                          OR record_origin = 'supplemental' AND strict_training_eligible <> 0"""
                ).fetchone()[0]
                == 0,
                "Processed physicochemical labels are incomplete or marked trainable",
            )
        staged.replace(output)
    return {
        "assay_observations": main["partitions"]["development"],
        "frozen_eligible": frozen["eligible_observations"],
        "phopt_rows": phopt["table"]["rows"],
        "phenv_processed_rows": phenv_rows,
        "physchem_snapshot_rows": snapshot_physchem,
        "physchem_supplemental_rows": supplemental_physchem,
        "supplemental_reference_rows": reference_count,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--snapshot", type=Path, default=SNAPSHOT)
    parser.add_argument("--views", type=Path, default=WORK / "views")
    parser.add_argument(
        "--phopt-manifest", type=Path, default=WORK / "ephod/auxiliary-data/phopt_manifest.json"
    )
    parser.add_argument(
        "--phenv-manifest", type=Path, default=WORK / "ephod/pretraining-data/phenv_manifest.json"
    )
    parser.add_argument("--registry", type=Path)
    parser.add_argument("--reference-evidence", type=Path, action="append", default=[])
    parser.add_argument("--output", type=Path, default=WORK / "ephod-training/data/training.sqlite")
    args = parser.parse_args()
    summary = build(
        args.snapshot,
        args.views,
        args.phopt_manifest,
        args.phenv_manifest,
        args.output,
        args.registry,
        args.reference_evidence,
    )
    print(f"{args.output}: {json.dumps(summary, sort_keys=True)}")


if __name__ == "__main__":
    main()
