"""Audit the metadata and matched-sample prerequisites of the expansion report."""

import argparse
from collections import Counter, defaultdict
import csv
from io import TextIOWrapper
import json
from pathlib import Path
import re
from zipfile import ZipFile

from build_report_views import ARCHIVE_ROOT, digest, write_table
from verify_dataset import require, verify

HOST_ROOT = "github_hf/root/"
VERSIONED_ASSEMBLY = re.compile(r"GC[AF]_\d+\.\d+")
PRIMARY_ENDPOINTS = {"physical", "chemical", "functional"}
VERIFIED_TREATED_SAMPLE_LINKS = {"confirmed_shared_aliquot", "confirmed_split_from_same_treated_sample"}
FUNCTIONAL_RETENTION_TASKS = {
    "bli_binding_response",
    "column_dbc_retention",
    "enzyme_residual_activity_after_alkali",
    "enzyme_residual_activity_after_alkali_heat",
    "reference_sweetness_threshold_after_alkali_heat",
    "spr_binding_response",
}
C125_REFERENCE = {
    "record_type": "independent_host_reference_metadata",
    "strain": "Halalkalibacterium halodurans C-125",
    "culture_accessions": ["DSM 18197", "JCM 9153", "ATCC BAA-125"],
    "bacdive_id": 1119,
    "refseq_assembly": "GCF_000011145.1",
    "genbank_assembly": "GCA_000011145.1",
    "biosample": "SAMD00061093",
    "bioproject": "PRJNA235",
    "protein_retention_labels": 0,
    "sources": [
        "https://www.dsmz.de/collection/catalogue/details/culture/DSM-18197",
        "https://bacdive.dsmz.de/strain/1119",
        "https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_000011145.1/",
        "https://www.ncbi.nlm.nih.gov/bioproject/235",
    ],
}


def archive_rows(archive, name):
    with TextIOWrapper(archive.open(ARCHIVE_ROOT + HOST_ROOT + name), encoding="utf-8-sig") as handle:
        return list(csv.DictReader(handle))


def host_review(archive_path):
    with ZipFile(archive_path) as archive:
        candidates = archive_rows(archive, "combined_alkaliphile_strain_candidates.csv")
        growth = archive_rows(archive, "bacdive_combined80_ph_observations.csv")
        assemblies = archive_rows(archive, "bacdive_combined80_assembly_manifest.csv")
    candidate_ids = [row["bacdive_id"] for row in candidates]
    require(len(candidate_ids) == len(set(candidate_ids)) and all(candidate_ids), "Ambiguous archive strain IDs")
    pH_rows = defaultdict(list)
    assembly_rows = defaultdict(list)
    for row in growth:
        require(row["protein_retention_label"].casefold() == "false", "Host pH record contains a protein label")
        pH_rows[row["bacdive_id"]].append(row)
    for row in assemblies:
        require(row["protein_retention_label"].casefold() == "false", "Assembly row contains a protein label")
        assembly_rows[row["bacdive_id"]].append(row)
    require(pH_rows.keys() <= set(candidate_ids) and assembly_rows.keys() <= set(candidate_ids),
            "Archive metadata contains a non-candidate strain")
    records = []
    for i, key in enumerate(candidate_ids, start=2):
        typed = Counter(row["test_type"] for row in pH_rows[key])
        mappings = assembly_rows[key]
        records.append({
            "candidate_source_csv_line": i,
            "growth_assay_metadata_rows": len(pH_rows[key]),
            "test_types_json": json.dumps(typed, sort_keys=True),
            "records_with_source_ref": sum(bool(row["source_ref"]) for row in pH_rows[key]),
            "assembly_mapping_rows": len(mappings),
            "versioned_assembly_rows": sum(
                bool(VERSIONED_ASSEMBLY.fullmatch(row["assembly_accession_base"])) for row in mappings
            ),
            "protein_retention_labels": 0,
        })
    summary = {
        "source_archive_sha256": digest(archive_path),
        "scope": "Typed private source-row inventory, with no strain names, pH values, assemblies or sequences exported.",
        "candidate_rows": len(records),
        "host_measurement_rows": len(growth),
        "growth_test_types": dict(Counter(row["test_type"] for row in growth)),
        "assembly_mapping_rows": len(assemblies),
        "candidates_with_assembly_mapping": sum(bool(rows) for rows in assembly_rows.values()),
        "versioned_assembly_rows": sum(row["versioned_assembly_rows"] for row in records),
    }
    anchor_matches = candidate_ids.count(str(C125_REFERENCE["bacdive_id"]))
    return summary, records, anchor_matches


def quantitative_domains(members):
    return {
        "functional" if row["task_id"] in FUNCTIONAL_RETENTION_TASKS else row["domain"]
        for row, _ in members
        if row["label_kind"] != "qualitative" and row["evidence_role"] != "conflict" and not row["duplicate_of"]
    }


def exact_treatment(exposure):
    return bool((exposure["ph"] or exposure["alkali_molar"]) and exposure["temperature_c"] and exposure["duration_h"])


def bridge_review(tables):
    samples = defaultdict(list)
    constructs = {row["construct_id"]: row for row in tables["constructs"]}
    exposures = {row["exposure_id"]: row for row in tables["exposures"]}
    for row in tables["observations"]:
        metadata = json.loads(row["measurement_json"])
        if sample_id := metadata.get("bridge_sample_id"):
            samples[row["study_id"], row["construct_id"], sample_id].append((row, metadata))
    review = []
    for (study_id, construct_id, sample_id), members in sorted(samples.items()):
        endpoints = sorted({row["domain"] for row, _ in members})
        scopes = {metadata.get("bridge_linkage_scope", "") for _, metadata in members}
        aliquot_confirmed = all(metadata.get("aliquot_linkage") == "confirmed_shared_aliquot" for _, metadata in members)
        complete_chain = constructs[construct_id]["sequence_status"] in {"verified_complete", "verified_reconstructed"}
        # The normalized exposure ID includes buffer, sample state and protocol steps.
        by_exposure = defaultdict(list)
        for row, metadata in members:
            by_exposure[row["exposure_id"]].append((row, metadata))
        linked_by_exposure = {
            exposure_id: [(row, metadata) for row, metadata in records
                          if metadata.get("aliquot_linkage") in VERIFIED_TREATED_SAMPLE_LINKS]
            for exposure_id, records in by_exposure.items()
        }
        qualified = sorted(exposure_id for exposure_id, records in linked_by_exposure.items()
                           if complete_chain and exact_treatment(exposures[exposure_id])
                           and PRIMARY_ENDPOINTS <= quantitative_domains(records))
        review.append({
            "study_id": study_id, "construct_id": construct_id, "bridge_sample_id": sample_id,
            "observation_count": len(members), "domains": endpoints,
            "quantitative_domains": sorted(quantitative_domains(members)),
            "reported_linkage_scope": sorted(scopes), "full_chain_qualified": complete_chain,
            "core_treatment_conditions_present": all(exact_treatment(exposures[key]) for key in by_exposure),
            "shared_treatment_signature": len(by_exposure) == 1,
            "shared_aliquot_explicit": aliquot_confirmed,
            "qualified_exposure_ids": qualified,
            "strict_quantitative_triplet": bool(qualified),
        })
    return review


def verified_mapping_summary(proof_paths, archive_hash):
    strains = set()
    ph_rows = set()
    mappings = {}
    for proof_path in proof_paths:
        proof = json.loads(proof_path.read_text(encoding="utf-8"))
        require(proof["archive"]["sha256"] == archive_hash, "Assembly verification refers to a different source archive")
        require(proof["observation_role"] == "host_reference_metadata_only", "Assembly verification includes other data")
        rows = proof["verified_mappings"]
        counts = proof["verification_counts"]
        table = proof["csv"]
        require(re.fullmatch(r"host_accession_(reconciliation|addendum)\.csv", table["filename"]),
                "Unexpected host reconciliation table")
        require(digest(proof_path.with_name(table["filename"])) == table["sha256"], "Host reconciliation table changed")
        require(len(rows) == table["rows"] == counts["verified_assembly_pairs"], "Assembly verification counts differ")
        require(counts["protein_retention_labels"] == 0, "Host reconciliation unexpectedly claims protein labels")
        for strain in proof["strains"]:
            strains.add(strain["bacdive_id"])
            ph_rows.update(row["row_sha256"] for row in strain["archived_host_ph_records"])
        for row in rows:
            key = row["archived_assembly_mapping"]["row_sha256"]
            mapping = row["bacdive_id"], row["genbank"]["accession"], row["refseq"]["accession"], row["genbank"]["biosample"]
            require(row["protein_retention_label"] is False and mapping[-1] == row["refseq"]["biosample"],
                    "Verify the host-only scope and paired BioSample")
            require(mappings.setdefault(key, mapping) == mapping, "Conflicting versions for one archived assembly mapping")
    require(all(row[0] in strains for row in mappings.values()), "Assembly mapping lacks a verified strain")
    return {
        "risk_group_1_strains": len(strains),
        "archived_host_ph_observations": len(ph_rows),
        "verified_assembly_pairs": len(set(mappings.values())),
        "distinct_biosample_accessions": len({row[-1] for row in mappings.values()}),
        "protein_retention_labels": 0,
    }


def write_public_summary(public_snapshot, private_tables, hosts, anchor_matches, directory, host_proofs=()):
    public_tables = verify(public_snapshot)
    bridges = bridge_review(public_tables)
    summary = {
        "snapshot_manifest_sha256": digest(public_snapshot / "manifest.json"),
        "host_source_inventory": hosts,
        "retrospective_bridge_group_count": len(bridges),
        "retrospective_bridge_observations": sum(row["observation_count"] for row in bridges),
        "strict_quantitative_triplets": sum(len(row["qualified_exposure_ids"]) for row in bridges),
        "prospective_verified_records": sum(row["partition"] == "blind_test" for row in public_tables["splits"]),
        "host_reference_anchor": {**C125_REFERENCE, "archive_candidate_matches": anchor_matches},
    }
    for scope, tables in (("public", public_tables), ("local", private_tables)):
        summary[f"{scope}_bridge_panel_observations"] = sum(
            bool(json.loads(row["measurement_json"]).get("bridge_panel_id"))
            for row in tables["observations"]
        )
        summary[f"{scope}_development_rows"] = sum(row["partition"] == "development" for row in tables["splits"])
    # This audit reads snapshots and the source archive. Prospective receipts are audited separately.
    summary["prospective_family_registrations_verified"] = 0
    summary["premeasurement_prediction_receipts_verified"] = 0
    if host_proofs:
        summary["host_accession_reconciliation"] = verified_mapping_summary(host_proofs, hosts["source_archive_sha256"])
    (directory / "public_readiness_summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")


def build(snapshot, source_archive, directory, public_snapshot=None, host_proofs=()):
    tables = verify(snapshot)
    hosts, host_index, anchor_matches = host_review(source_archive)
    bridges = bridge_review(tables)
    directory.mkdir(parents=True, exist_ok=True)
    name = "host_registry_review.csv"
    index = {name: write_table(directory, name, tuple(host_index[0]), host_index)}
    report = {
        "snapshot_manifest_sha256": digest(snapshot / "manifest.json"),
        "host_review": {**hosts, "table": index},
        "retrospective_bridge_review": bridges,
        "strict_quantitative_triplets": sum(len(row["qualified_exposure_ids"]) for row in bridges),
        "prospective_verified_records": sum(r["partition"] == "blind_test" for r in tables["splits"]),
    }
    (directory / "report_readiness.json").write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    if public_snapshot is not None:
        write_public_summary(public_snapshot, tables, hosts, anchor_matches, directory, host_proofs)
    print(f"{len(host_index)} host index rows; {len(bridges)} retrospective sample groups; "
          f"{report['strict_quantitative_triplets']} qualified quantitative triplets")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("snapshot", "source_archive", "output"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--public-snapshot", type=Path, help="Write an aggregate companion for this public snapshot")
    parser.add_argument("--host-proof", type=Path, action="append", default=[],
                        help="Include checked reconciliation counts. Repeat for additional proofs.")
    args = parser.parse_args()
    build(args.snapshot, args.source_archive, args.output, args.public_snapshot, args.host_proof)
