"""Register the official EpHod pHenv table and stream its original partitions."""

import argparse
import csv
import hashlib
import json
import math
import os
import sys
from collections import Counter
from pathlib import Path
from tempfile import NamedTemporaryFile

from build_dataset import AMINO_ACIDS
from mac_training_ephod_import import digest
from mac_training_phenv_audit import README_COUNTS, RELEASE_MD5, SOURCE, SPLITS

FILENAME = "pHenv_data.csv"
COLUMNS = ("", "Accession", "Organism", "Sample Weight", "pHenv", "Split", "Sequence")


def verify_source(reference):
    with reference.open("rb") as stream:
        checksum = hashlib.file_digest(stream, "md5").hexdigest()
    if checksum != RELEASE_MD5:
        raise ValueError(f"{reference}: checksum differs from the official Zenodo CSV")


def read_rows(stream):
    reader = csv.DictReader(stream)
    if tuple(reader.fieldnames or ()) != COLUMNS:
        raise ValueError("pHenv CSV headers differ from the official table")
    for index, row in enumerate(reader, 1):
        if None in row or any(value is None for value in row.values()):
            raise ValueError(f"Malformed pHenv row {index}")
        split = SPLITS.get(row["Split"].strip().casefold())
        if split not in README_COUNTS:
            raise ValueError(f"Unknown official pHenv split on row {index}: {row['Split']!r}")
        yield split, row


def register(reference, output):
    verify_source(reference)
    with reference.open(encoding="utf-8-sig", newline="") as stream:
        counts = Counter(split for split, _ in read_rows(stream))
    if counts != README_COUNTS:
        raise ValueError(f"pHenv partition counts differ from the official release: {counts}")

    output.mkdir(parents=True, exist_ok=True)
    manifest = {
        "schema_version": 1,
        "task_id": "ephod_phenv",
        "evidence_role": "environmental_pH_pretraining",
        "label_definition": "Optimal growth pH of the organism that supplies the protein sequence",
        "source_record_url": SOURCE,
        "source_doi": "10.5281/zenodo.14252615",
        "license": "CC-BY-4.0",
        "source_file": {
            "path_relative_to_manifest": os.path.relpath(reference.resolve(), output.resolve()),
            "download_url": f"{SOURCE}/files/{FILENAME}?download=1",
            "bytes": reference.stat().st_size,
            "md5": RELEASE_MD5,
            "sha256": digest(reference),
        },
        "columns": {
            "sequence": "Sequence",
            "organism": "Organism",
            "label": "pHenv",
            "sample_weight": "Sample Weight",
            "split": "Split",
        },
        "rows": sum(counts.values()),
        "official_split_counts": dict(sorted(counts.items())),
        "alkali_activity_or_integrity_supervised_rows": 0,
    }
    destination = output / "phenv_manifest.json"
    with NamedTemporaryFile(mode="w", encoding="utf-8", dir=output, delete=False) as stream:
        temporary = Path(stream.name)
        try:
            json.dump(manifest, stream, indent=2)
            stream.write("\n")
            stream.close()
            temporary.replace(destination)
        finally:
            temporary.unlink(missing_ok=True)
    return destination


PROCESSED_FIELDS = (
    "source_row",
    "accession",
    "organism",
    "sample_weight",
    "phenv",
    "official_split",
    "sequence_length",
    "sequence_sha256",
)


def processed_rows(reference):
    """Validate the official CSV and yield one processed environmental-pH row."""
    verify_source(reference)
    counts = Counter()
    with reference.open(encoding="utf-8-sig", newline="") as stream:
        for index, (split, row) in enumerate(read_rows(stream), 1):
            sequence = row["Sequence"]
            weight, optimum = float(row["Sample Weight"]), float(row["pHenv"])
            if (
                int(row[""]) != index
                or not row["Accession"]
                or not row["Organism"]
                or not AMINO_ACIDS.fullmatch(sequence)
                or not math.isfinite(weight)
                or weight <= 0
                or not math.isfinite(optimum)
            ):
                raise ValueError(f"Invalid pHenv source row {row['']!r}")
            counts[split] += 1
            yield {
                "source_row": index,
                "accession": row["Accession"],
                "organism": row["Organism"],
                "sample_weight": weight,
                "phenv": optimum,
                "official_split": split,
                "sequence_length": len(sequence),
                "sequence_sha256": hashlib.sha256(sequence.encode("ascii")).hexdigest(),
            }
    if counts != README_COUNTS:
        raise ValueError(f"pHenv partition counts differ from the official release: {dict(counts)}")


def add_processed_phenv(connection, reference):
    """Store processed pHenv rows. Sequences stay in the checksummed source CSV."""
    connection.execute("""
        CREATE TABLE ephod_phenv (
            source_row INTEGER PRIMARY KEY,
            accession TEXT NOT NULL,
            organism TEXT NOT NULL,
            sample_weight REAL NOT NULL,
            phenv REAL NOT NULL,
            official_split TEXT NOT NULL,
            sequence_length INTEGER NOT NULL,
            sequence_sha256 TEXT NOT NULL
        )
    """)
    pending = []
    total = 0
    statement = f"INSERT INTO ephod_phenv VALUES ({', '.join('?' for _ in PROCESSED_FIELDS)})"
    for row in processed_rows(reference):
        pending.append(tuple(row[field] for field in PROCESSED_FIELDS))
        if len(pending) == 20_000:
            connection.executemany(statement, pending)
            total += len(pending)
            pending.clear()
    if pending:
        connection.executemany(statement, pending)
        total += len(pending)
    expected = sum(README_COUNTS.values())
    if total != expected:
        raise ValueError(f"Processed {total} pHenv rows, expected {expected}")
    return total


def write_partition(manifest, split, output):
    registration = json.loads(manifest.read_text(encoding="utf-8"))
    reference = manifest.parent / registration["source_file"]["path_relative_to_manifest"]
    verify_source(reference)
    with reference.open(encoding="utf-8-sig", newline="") as stream:
        writer = csv.DictWriter(output, fieldnames=COLUMNS, lineterminator="\n")
        writer.writeheader()
        writer.writerows(row for row_split, row in read_rows(stream) if row_split == split)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    registration = commands.add_parser("register", help="Verify and register the original CSV")
    registration.add_argument("--reference", required=True, type=Path)
    registration.add_argument("--output", required=True, type=Path)
    partition = commands.add_parser("partition", help="Write an official split as CSV to stdout")
    partition.add_argument("--manifest", required=True, type=Path)
    partition.add_argument("--split", required=True, choices=tuple(README_COUNTS))
    args = parser.parse_args()
    if args.command == "register":
        print(register(args.reference, args.output))
    else:
        write_partition(args.manifest, args.split, sys.stdout)


if __name__ == "__main__":
    main()
