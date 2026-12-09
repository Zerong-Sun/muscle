"""Materialize the expansion report's evidence views from a verified release."""

import argparse
from collections import Counter, defaultdict
import csv
from hashlib import file_digest
from io import TextIOWrapper
import json
from pathlib import Path
from zipfile import ZipFile

from verify_dataset import require, verify

DIRECT_TASKS = {"enzyme_residual_activity_after_alkali", "column_dbc10"}
ARCHIVE_ROOT = "alkali_data_expansion/"
HOST_ASSETS = (
    ("github_hf/root/combined_alkaliphile_strain_candidates.csv", "strain_candidates",
     "https://api.bacdive.dsmz.de/"),
    ("github_hf/root/bacdive_combined80_ph_observations.csv", "host_growth_ph_records",
     "https://api.bacdive.dsmz.de/"),
    ("github_hf/root/bacdive_combined80_assembly_manifest.csv", "assembly_mapping_rows",
     "https://api.bacdive.dsmz.de/"),
    ("github_hf/root/genomespot_training_data.tsv", "raw_host_genome_rows",
     "https://github.com/cultivarium/GenomeSPOT"),
)


def read_summary(archive_path):
    report = []
    with ZipFile(archive_path) as archive:
        recorded = json.loads(archive.read(ARCHIVE_ROOT + "QC_REPORT.json"))
        for member, unit, url in HOST_ASSETS:
            with TextIOWrapper(archive.open(ARCHIVE_ROOT + member), encoding="utf-8-sig") as handle:
                delim = "\t" if member.endswith(".tsv") else ","
                count = sum(1 for _ in csv.DictReader(handle, delimiter=delim))
            require(count == recorded["files"][member]["rows"], f"{member}: host source row count changed")
            report.append({
                "source_member": member, "source_url": url, "record_unit": unit, "count": count,
                "evidence_scope": "host_environment_only",
                "protein_retention_labels": 0, "records_redistributed_in_view": 0,
            })
        with TextIOWrapper(archive.open(ARCHIVE_ROOT + "host_environment/c125_UP000001258.fasta"),
                           encoding="utf-8") as fasta:
            reference_count = sum(line.startswith(">") for line in fasta)
        report_members = [name for name in archive.namelist() if name.endswith("/alkali_data_expansion_report.html")]
        require(len(report_members) == 1, "Expected one expansion report in source archive")
        with archive.open(report_members[0]) as source:
            report_hash = file_digest(source, "sha256").hexdigest()
        return report, reference_count, recorded["files"], report_hash


def write_table(directory, name, fields, rows):
    path = directory / name
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    return {"rows": len(rows), "sha256": digest(path)}


def digest(path):
    with path.open("rb") as handle:
        return file_digest(handle, "sha256").hexdigest()


def read_frozen_table(directory, filename, manifest):
    entry = manifest["tables"][filename]
    path = directory / filename
    require(digest(path) == entry["sha256"], f"{filename}: freeze checksum differs")
    with path.open(encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle))
    require(len(rows) == entry["rows"], f"{filename}: freeze row count differs")
    return rows


def build(snapshot, archive_path, directory):
    tables = verify(snapshot)
    observations = {row["observation_id"]: row for row in tables["observations"]}
    groups = {row["observation_id"]: row["evidence_group"] for row in tables["splits"]}
    direct = [
        {
            "observation_id": oid, "task_id": row["task_id"], "evidence_group": groups[oid],
            "label_kind": row["label_kind"], "exposure_id": row["exposure_id"],
        }
        for oid, row in observations.items()
        if row["task_id"] in DIRECT_TASKS and row["candidate_status"] == "direct_full_sequence_candidate"
    ]
    chemical = [
        {
            "observation_id": site["observation_id"], "site_number": site["site_number"],
            "task_id": observations[site["observation_id"]]["task_id"],
            "label_kind": observations[site["observation_id"]]["label_kind"],
            "evidence_group": groups[site["observation_id"]],
        }
        for site in tables["site_measurements"]
    ]
    auxiliary = [
        {
            "observation_id": oid, "task_id": row["task_id"], "source_id": row["source_id"],
            "unit": row["unit"], "evidence_group": groups[oid],
        }
        for oid, row in observations.items() if row["evidence_role"] == "auxiliary"
    ]
    # Use scoped food and production references with no direct retention label.
    reference_origins = {
        "ephod_zenodo_14252615": "reviewed_food_and_production_EpHod_reference",
        "10.4014/jmb.2111.11017": "CelA203_natural_reference",
    }
    chains_by_construct = defaultdict(list)
    for chain in tables["chains"]:
        chains_by_construct[chain["construct_id"]].append(chain)
    direct_hashes = {
        chain["sequence_sha256"]
        for row in observations.values() if row["evidence_role"] == "direct"
        for chain in chains_by_construct[row["construct_id"]]
    }
    allowed_chains = {}
    for oid, row in observations.items():
        origin = reference_origins.get(row["source_id"])
        if origin is None:
            continue
        for chain in chains_by_construct[row["construct_id"]]:
            key = chain["sequence_sha256"]
            if key in direct_hashes:
                continue
            entry = allowed_chains.setdefault(key, {
                "chain_id": chain["chain_id"], "sequence_sha256": key,
                "evidence_group": groups[oid], "origin": origin,
                "retention_label": "", "known_auxiliary_task": row["task_id"] if row["evidence_role"] == "auxiliary" else "",
            })
            require(entry["evidence_group"] == groups[oid], "Identical chains cross evidence groups")
    hosts, references, archive_counts, report_hash = read_summary(archive_path)
    by_source = defaultdict(list)
    for row in observations.values():
        by_source[row["source_id"]].append(row)
    source_fields = ("source_id", "observations", "constructs", "exposures", "studies", "evidence_groups")
    source_rows = [
        dict(zip(source_fields, (
            source_id, len(members), len({row["construct_id"] for row in members}),
            len({row["exposure_id"] for row in members}), len({row["study_id"] for row in members}),
            len({groups[row["observation_id"]] for row in members}),
        ), strict=True))
        for source_id, members in sorted(by_source.items())
    ]
    directory.mkdir(parents=True, exist_ok=True)
    artifacts = {
        "direct_retention.csv": write_table(directory, "direct_retention.csv",
            ("observation_id", "task_id", "evidence_group", "label_kind", "exposure_id"), direct),
        "chemical_site.csv": write_table(directory, "chemical_site.csv",
            ("observation_id", "site_number", "task_id", "label_kind", "evidence_group"), chemical),
        "auxiliary_assay.csv": write_table(directory, "auxiliary_assay.csv",
            ("observation_id", "task_id", "source_id", "unit", "evidence_group"), auxiliary),
        "host_environment.csv": write_table(directory, "host_environment.csv",
            ("source_member", "source_url", "record_unit", "count", "evidence_scope",
             "protein_retention_labels", "records_redistributed_in_view"), hosts),
        "unlabeled_sequence.csv": write_table(directory, "unlabeled_sequence.csv",
            ("chain_id", "sequence_sha256", "evidence_group", "origin", "retention_label",
             "known_auxiliary_task"), list(allowed_chains.values())),
        "source_coverage.csv": write_table(directory, "source_coverage.csv", source_fields, source_rows),
    }
    report = {
        "snapshot_manifest_sha256": digest(snapshot / "manifest.json"),
        "raw_expansion_archive_sha256": digest(archive_path),
        "expansion_report_sha256": report_hash,
        "views": artifacts,
        "unique_retention_challenge_conditions": len({r["exposure_id"] for r in direct}),
        "retention_by_task": dict(Counter(r["task_id"] for r in direct)),
        "archive_only_reference_proteome_sequences": references,
        "archive_only_aggregation_rows": archive_counts[
            "github_hf/huggingface/pH4_aggregation_auxiliary_decoded.csv"]["rows"],
        "archive_only_unmapped_delmar_rows": archive_counts[
            "chemical/delmar2019_2020_corrected_Data_S1_raw.csv"]["rows"],
        "notes": [
            "Views link to existing observations; their counts are not additive.",
            "Host view is source inventory, without strain-level export or protein labels.",
            "Unlabeled means unlabeled for retention; known pH labels remain auxiliary.",
            "Apply evidence-group and fold exclusions before creating any augmented data.",
        ],
    }
    (directory / "report_views_manifest.json").write_text(
        json.dumps(report, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )
    print({name: item["rows"] for name, item in artifacts.items()})


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("snapshot", type=Path)
    parser.add_argument("archive", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    build(args.snapshot, args.archive, args.output)
