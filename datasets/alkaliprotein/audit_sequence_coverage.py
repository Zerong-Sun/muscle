"""Inventory construct-level sequence evidence for every snapshot observation."""

import argparse
from collections import Counter, defaultdict
import csv
from hashlib import file_digest
import json
from pathlib import Path

from verify_dataset import require, verify


FULL_CHAIN = {"verified_complete", "verified_reconstructed"}
SEQUENCE_STATUSES = ("verified_complete", "verified_reconstructed", "reference_only", "unknown")
CHAIN_SOURCE_FIELDS = (
    "sequence_provenance", "sequence_locator", "sequence_source", "sequence_source_file",
    "reference_accession", "reference_sequence_url", "source_locator", "source_url", "construct_source",
)


def digest(path):
    with path.open("rb") as handle:
        return file_digest(handle, "sha256").hexdigest()


def write_csv(path, columns, rows):
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def inventory(snapshot, output, source_root=None):
    tables = verify(snapshot)
    manifest = json.loads((snapshot / "manifest.json").read_text(encoding="utf-8"))
    inputs = manifest.get("known_inputs", {})
    if source_root is not None:
        for name, expected in inputs.items():
            source_path = source_root / name
            require(source_path.is_file() and digest(source_path) == expected, f"{name}: source file differs from snapshot")
    constructs = {row["construct_id"]: row for row in tables["constructs"]}
    chains = defaultdict(list)
    chain_provenance = {}
    for row in tables["chains"]:
        chains[row["construct_id"]].append(row)
        meta = json.loads(row["metadata_json"])
        chain_provenance[row["chain_id"]] = {key: meta[key] for key in CHAIN_SOURCE_FIELDS if meta.get(key)}

    entries = []
    by_source = defaultdict(Counter)
    construct_counts = defaultdict(set)
    for row in sorted(tables["observations"], key=lambda row: row["observation_id"]):
        construct = constructs[row["construct_id"]]
        chain_rows = sorted(chains[construct["construct_id"]], key=lambda row: row["chain_id"])
        status = construct["sequence_status"]
        require(status in SEQUENCE_STATUSES, f"{construct['construct_id']}: unknown sequence status")
        require(bool(chain_rows) == (status != "unknown"), f"{construct['construct_id']}: sequence status/chain mismatch")
        meta = json.loads(construct["metadata_json"])
        process_only = meta.get("sequence_release_scope") == "process_observation_only"
        pointers = [chain_provenance[chain["chain_id"]] for chain in chain_rows]
        if status in FULL_CHAIN:
            gap = ""
        elif status == "reference_only":
            gap = "reference_chain_only_actual_assayed_chain_unconfirmed"
        elif process_only:
            gap = "process_observation_without_assayed_chain"
        else:
            gap = meta.get("sequence_review_gap", "no_chain_sequence_bound_to_observation")
        entries.append({
            "observation_id": row["observation_id"],
            "source_id": row["source_id"],
            "source_url": row["source_url"],
            "source_locator": row["source_locator"],
            "source_input_path": row["input_path"],
            "source_input_sha256": inputs.get(row["input_path"], ""),
            "construct_id": construct["construct_id"],
            "sequence_status": status,
            "chain_count": len(chain_rows),
            "chain_ids": json.dumps([chain["chain_id"] for chain in chain_rows]),
            "sequence_sha256": json.dumps([chain["sequence_sha256"] for chain in chain_rows]),
            "chain_provenance": json.dumps(pointers, ensure_ascii=False),
            "recorded_sequence_scope": meta.get("sequence_scope") or meta.get("sequence_release_scope") or "",
            "assay_evidence_role": row["evidence_role"],
            "sequence_gap": gap,
            "source_label_correction": json.dumps(meta["sequence_label_correction"], ensure_ascii=False)
            if "sequence_label_correction" in meta else "",
        })
        source = row["source_id"]
        by_source[source][status] += 1
        by_source[source]["process_observation_only"] += process_only
        construct_counts[source].add(construct["construct_id"])

    outputs = sorted(by_source, key=lambda source: (-sum(by_source[source][s] for s in SEQUENCE_STATUSES), source))
    summary = [{
        "source_id": source,
        "observations": sum(by_source[source][s] for s in SEQUENCE_STATUSES),
        "constructs": len(construct_counts[source]),
        **{s: by_source[source][s] for s in SEQUENCE_STATUSES},
        "process_observation_only": by_source[source]["process_observation_only"],
    } for source in outputs]
    require(sum(row["observations"] for row in summary) == len(entries), "Source rows do not cover the snapshot")
    require(entries, "Snapshot has no observations to inventory")
    output.mkdir(parents=True, exist_ok=True)
    names = "observations_sequence_evidence.csv", "sequence_coverage_by_source.csv"
    write_csv(output / names[0], tuple(entries[0]), entries)
    write_csv(output / names[1], tuple(summary[0]), summary)
    statuses = Counter(row["sequence_status"] for row in entries)
    totals = {
        "snapshot_manifest_sha256": digest(snapshot / "manifest.json"),
        "observations": len(entries),
        "constructs": len(constructs),
        "observations_with_chain": len(entries) - statuses["unknown"],
        "observations_with_full_assayed_chain_evidence": sum(statuses[s] for s in FULL_CHAIN),
        "sequence_evidence_counts": dict(statuses),
        "distinct_chain_sequences": len({row["sequence_sha256"] for row in tables["chains"]}),
        "process_observation_only": sum(row["process_observation_only"] for row in summary),
        "local_input_files_declared": len(inputs),
        "local_input_files_verified": len(inputs) if source_root is not None else 0,
        "artifact_sha256": {name: digest(output / name) for name in names},
        "scope": "Snapshot keys, chain bytes and stored sequence evidence grades. Primary-source closure is a separate check.",
    }
    (output / "sequence_coverage_summary.json").write_text(json.dumps(totals, indent=2) + "\n", encoding="utf-8")
    print(f"{len(entries):,} observations inventoried; {totals['observations_with_full_assayed_chain_evidence']:,} with full-chain evidence")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("snapshot", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--source-root", type=Path, help="Verify declared local input files from this repository root")
    args = parser.parse_args()
    inventory(args.snapshot, args.output, args.source_root)
