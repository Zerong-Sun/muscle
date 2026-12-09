"""Prepare the complete Zenodo EpHod pHopt set for a separate auxiliary task."""

import argparse
import csv
import json
from collections import Counter, defaultdict
from hashlib import md5, sha256
from io import StringIO
from math import isfinite
from os.path import relpath
from pathlib import Path
from tempfile import TemporaryDirectory

from build_auxiliary import MD5, SOURCE
from build_dataset import AMINO_ACIDS, digest

SOURCE_COLUMNS = (
    "",
    "Accession",
    "Organism",
    "EC Number",
    "Sample Weight",
    "pHopt",
    "Split",
    "Test <20% to Train",
    "Sequence",
)
EXPECTED_PARTITIONS = {"training": 7124, "validation": 760, "testing": 1971}
COLUMNS = (
    "source_row",
    "accession",
    "organism",
    "ec_number",
    "sample_weight",
    "phopt",
    "official_split",
    "official_test_lt20_to_train",
    "fit_split",
    "exclusion_reason",
    "sequence_sha256",
    "sequence",
)


def load_official_rows(contents):
    if md5(contents, usedforsecurity=False).hexdigest() != MD5:
        raise ValueError("pHopt CSV does not match the Zenodo v2 deposit")
    reader = csv.DictReader(StringIO(contents.decode("utf-8-sig"), newline=""), strict=True)
    if tuple(reader.fieldnames or ()) != SOURCE_COLUMNS:
        raise ValueError("Unexpected EpHod pHopt columns")

    rows = []
    source_ids = set()
    partitions = Counter()
    for row in reader:
        if None in row or any(value is None for value in row.values()):
            raise ValueError(f"Malformed pHopt CSV record ending on line {reader.line_num}")
        source_id = int(row[""])
        official = row["Split"]
        split = official.casefold()
        sequence = row["Sequence"]
        weight, optimum = float(row["Sample Weight"]), float(row["pHopt"])
        if (
            source_id <= 0
            or source_id in source_ids
            or split not in EXPECTED_PARTITIONS
            or not AMINO_ACIDS.fullmatch(sequence)
            or not row["Accession"]
            or not row["Organism"]
            or not row["EC Number"]
            or not isfinite(weight)
            or weight <= 0
            or not isfinite(optimum)
        ):
            raise ValueError(f"Invalid pHopt source row {source_id}")
        source_ids.add(source_id)
        partitions[split] += 1
        rows.append(
            {
                "source_row": source_id,
                "accession": row["Accession"],
                "organism": row["Organism"],
                "ec_number": row["EC Number"],
                "sample_weight": row["Sample Weight"],
                "phopt": row["pHopt"],
                "official_split": official,
                "official_test_lt20_to_train": row["Test <20% to Train"],
                "fit_split": split,
                "exclusion_reason": "",
                "sequence_sha256": sha256(sequence.encode("ascii")).hexdigest(),
                "sequence": sequence,
            }
        )
    if partitions != EXPECTED_PARTITIONS:
        raise ValueError(f"Unexpected EpHod pHopt split counts: {dict(partitions)}")
    return rows


def prepare(reference, output):
    if reference.resolve() == (output / "phopt.csv").resolve():
        raise ValueError("The prepared pHopt table needs a path distinct from the source CSV")
    contents = reference.read_bytes()
    rows = load_official_rows(contents)
    sequence_splits = defaultdict(set)
    for row in rows:
        sequence_splits[row["sequence_sha256"]].add(row["fit_split"])
    overlapping = {key for key, splits in sequence_splits.items() if len(splits) > 1}
    for row in rows:
        if row["sequence_sha256"] in overlapping:
            row["fit_split"] = "excluded"
            row["exclusion_reason"] = "exact_sequence_crosses_official_splits"

    output.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=output, prefix=".phopt-") as temporary:
        staged = Path(temporary)
        table = staged / "phopt.csv"
        with table.open("w", encoding="utf-8", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=COLUMNS, lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
        manifest = {
            "schema_version": 1,
            "task_id": "enzyme_catalytic_ph_optimum",
            "label_column": "phopt",
            "unit": "pH",
            "evidence_role": "auxiliary",
            "source": {
                "url": SOURCE,
                "version": "v2",
                "attribution": "Gado et al., Machine learning prediction of enzyme optimal pH",
                "license": "CC-BY-4.0",
                "path": relpath(reference.resolve(), start=output.resolve()),
                "md5": MD5,
                "sha256": sha256(contents).hexdigest(),
            },
            "table": {"path": table.name, "sha256": digest(table), "rows": len(rows)},
            "distinct_sequences": len(sequence_splits),
            "official_split_rows": dict(Counter(row["official_split"] for row in rows)),
            "fit_split_rows": dict(Counter(row["fit_split"] for row in rows)),
            "cross_split_exact_sequences": len(overlapping),
            "fit_split_rule": (
                "Preserve source partitions and exclude entire "
                "cross-partition exact-sequence groups."
            ),
            "scope": (
                "Catalytic pH optimum only. Label values are retained as published. "
                "Cross-task transfer requires a homology check against each held-out fold."
            ),
        }
        staged_manifest = staged / "phopt_manifest.json"
        staged_manifest.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
        table.replace(output / table.name)
        staged_manifest.replace(output / staged_manifest.name)
    return manifest


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reference", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    manifest = prepare(args.reference, args.output)
    print(f"{manifest['table']['rows']:,} pHopt rows written to {args.output / 'phopt.csv'}")


if __name__ == "__main__":
    main()
