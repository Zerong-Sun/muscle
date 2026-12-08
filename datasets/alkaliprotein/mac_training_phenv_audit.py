"""Audit local ESM/EpHod query contact with the official Zenodo pHenv release."""

import argparse
import csv
import hashlib
import json
import re
import subprocess
import tempfile
from collections import Counter, defaultdict
from contextlib import ExitStack
from pathlib import Path
from typing import NamedTuple

from mac_training_ephod_import import digest, read_fasta

SOURCE = "https://zenodo.org/records/14252615"
RELEASE_MD5 = "4708afb21c4a9f2e27733d26bfdfaabd"
README_COUNTS = {"training": 1708078, "validation": 188525}
SPLITS = {
    "train": "training",
    "training": "training",
    "valid": "validation",
    "validation": "validation",
    "test": "testing",
    "testing": "testing",
}
PROTEIN = re.compile(r"[ACDEFGHIKLMNPQRSTVWYBJOUXZ]+")
AMBIGUOUS = str.maketrans("BJOUZ", "XXXXX")
FULL_COVERAGE = 0.8
SENSITIVITY = 7.5
EVALUE = 0.001
PREFILTER_CAP = 2000


class Hit(NamedTuple):
    identity: float
    query_coverage: float
    reference_coverage: float
    evalue: float


def stage_partitions(reference, directory, query, sequence_column, split_column):
    """Stream exact comparisons and temporary search FASTAs without exporting reference IDs."""
    by_sequence = {sequence: key for key, sequence in query.items()}
    paths, handles = {}, {}
    counts, skipped, terminal_stop = Counter(), Counter(), Counter()
    exact = defaultdict(Counter)
    with reference.open(encoding="utf-8-sig", newline="") as stream, ExitStack() as files:
        reader = csv.DictReader(stream)
        if not {sequence_column, split_column} <= set(reader.fieldnames or ()):
            raise ValueError("pHenv CSV does not contain the named sequence and split columns")
        for ordinal, row in enumerate(reader, start=1):
            split_label = row[split_column]
            split = SPLITS.get((split_label or "").strip().casefold())
            if split is None:
                raise ValueError(f"Unrecognized pHenv split on data row {ordinal}: {split_label!r}")
            counts[split] += 1
            sequence = (row[sequence_column] or "").strip().upper()
            if key := by_sequence.get(sequence):
                exact[split][key] += 1
            if sequence.endswith("*"):
                sequence = sequence[:-1]
                terminal_stop[split] += 1
            if not PROTEIN.fullmatch(sequence):
                skipped[split] += 1
                continue
            if split not in paths:
                paths[split] = directory / f"{split}.fasta"
                handles[split] = files.enter_context(paths[split].open("w", encoding="ascii"))
            handles[split].write(f">r{ordinal}\n{sequence.translate(AMBIGUOUS)}\n")
    if "training" not in paths or not set(paths) - {"training"}:
        raise ValueError("pHenv requires searchable training and nontraining sequences")
    return paths, exact, counts, skipped, terminal_stop


def read_hits(path, query):
    top = {}
    n_hits = Counter()
    with path.open(encoding="ascii", newline="") as stream:
        for row in csv.reader(stream, delimiter="\t"):
            key, identity, query_cov, reference_cov, expectation = row
            hit = Hit(float(identity), float(query_cov), float(reference_cov), float(expectation))
            if key not in query or not all(0 <= value <= 1 for value in hit[:3]):
                raise ValueError("MMseqs2 returned an unknown query ID or invalid fraction")
            if min(hit.query_coverage, hit.reference_coverage) < FULL_COVERAGE:
                continue
            if not 0 <= hit.evalue <= EVALUE:
                continue
            n_hits[key] += 1
            if key not in top or hit_rank(hit) > hit_rank(top[key]):
                top[key] = hit
    return top, n_hits


def hit_rank(hit):
    return hit.identity, min(hit.query_coverage, hit.reference_coverage), -hit.evalue


def search(binary, query_path, query, targets, temporary, threads, memory_limit):
    version = subprocess.check_output([binary, "version"], text=True).strip()
    top, hits = {}, {}
    for split, target in sorted(targets.items()):
        output = temporary / f"{split}.tsv"
        command = [
            binary,
            "easy-search",
            query_path,
            target,
            output,
            temporary / f"mmseqs-{split}",
            "--search-type",
            "1",
            "-s",
            str(SENSITIVITY),
            "--alignment-mode",
            "3",
            "--cov-mode",
            "0",
            "-c",
            str(FULL_COVERAGE),
            "-e",
            str(EVALUE),
            "--max-seqs",
            str(PREFILTER_CAP),
            "--threads",
            str(threads),
            "--split-memory-limit",
            memory_limit,
            "--format-output",
            "query,fident,qcov,tcov,evalue",
            "--remove-tmp-files",
            "1",
            "-v",
            "1",
        ]
        subprocess.run(command, check=True)
        top[split], hits[split] = read_hits(output, query)
    return version, top, hits


def contact_rows(query, exact, top, hits):
    for key, sequence in sorted(query.items()):
        row = {"sequence_sha256": key, "query_length": len(sequence)}
        for label, splits in (("training", ["training"]), ("all", sorted(top))):
            exact_count = sum(exact[split][key] for split in splits)
            matches = [top[split][key] for split in splits if key in top[split]]
            best = max(matches, key=hit_rank) if matches else None
            row[f"exact_{label}"] = bool(exact_count)
            row[f"exact_reference_rows_{label}"] = exact_count
            row[f"homology_hits_{label}"] = sum(hits[split][key] for split in splits)
            row[f"max_identity_{label}"] = 1.0 if exact_count else best.identity if best else ""
            row[f"query_coverage_at_max_identity_{label}"] = (
                1.0 if exact_count else best.query_coverage if best else ""
            )
            row[f"reference_coverage_at_max_identity_{label}"] = (
                1.0 if exact_count else best.reference_coverage if best else ""
            )
        yield row


def audit(args):
    with args.reference.open("rb") as stream:
        official_md5 = hashlib.file_digest(stream, "md5").hexdigest()
    if official_md5 != RELEASE_MD5:
        raise ValueError("pHenv reference checksum differs from the official Zenodo CSV")
    query = read_fasta(args.query)
    with tempfile.TemporaryDirectory(prefix="alkali-phenv-", dir=args.scratch) as work:
        temporary = Path(work)
        targets, exact, counts, skipped, stops = stage_partitions(
            args.reference,
            temporary,
            query,
            args.sequence_column,
            args.split_column,
        )
        version, top, hits = search(
            args.mmseqs,
            args.query.resolve(),
            query,
            targets,
            temporary,
            args.threads,
            args.memory_limit,
        )
        rows = list(contact_rows(query, exact, top, hits))
    args.output.mkdir(parents=True, exist_ok=True)
    result = args.output / "phenv_contact_by_chain.csv"
    with result.open("w", encoding="ascii", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    summary = {
        "source": SOURCE,
        "reference_md5": official_md5,
        "query_fasta_sha256": digest(args.query),
        "contact_csv_sha256": digest(result),
        "query_sequences": len(query),
        "reference_rows_by_split": counts,
        "reference_rows_in_zenodo_readme": README_COUNTS,
        "unsearchable_reference_rows_by_split": skipped,
        "removed_terminal_stop_tokens_by_split": stops,
        "sequence_column": args.sequence_column,
        "split_column": args.split_column,
        "mmseqs2_version": version,
        "mmseqs2_protein_search": {
            "sensitivity": SENSITIVITY,
            "alignment_mode": 3,
            "minimum_bidirectional_coverage": FULL_COVERAGE,
            "maximum_evalue": EVALUE,
            "prefilter_candidates_per_query_per_split": PREFILTER_CAP,
            "threads": args.threads,
            "memory_limit_argument": args.memory_limit,
            "ambiguous_reference_residues": "B/J/O/U/Z converted to X for homology search",
        },
        "interpretation": "A missing hit is conditional on the search and candidate cap.",
    }
    for scope in ("training", "all"):
        values = [row[f"max_identity_{scope}"] for row in rows]
        summary[f"queries_with_exact_{scope}"] = sum(row[f"exact_{scope}"] for row in rows)
        summary[f"queries_with_detected_contact_{scope}"] = sum(value != "" for value in values)
        summary[f"queries_at_or_above_identity_{scope}"] = {
            str(cutoff): sum(value != "" and value >= cutoff for value in values)
            for cutoff in (0.3, 0.5, 0.8)
        }
    (args.output / "phenv_contact_summary.json").write_text(
        json.dumps(summary, indent=2) + "\n",
        encoding="utf-8",
    )
    print(f"pHenv contact audit completed for {len(query)} verified queries")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--reference", type=Path, required=True, help="Original Zenodo pHenv_data.csv"
    )
    parser.add_argument(
        "--query", type=Path, required=True, help="Eligible enzyme chains with SHA-256 IDs"
    )
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--mmseqs", default="mmseqs", help="Path to a local MMseqs2 binary")
    parser.add_argument("--threads", type=int, default=4)
    parser.add_argument("--memory-limit", default="4G")
    parser.add_argument("--scratch", type=Path, help="Local scratch location for search data")
    parser.add_argument("--sequence-column", default="Sequence")
    parser.add_argument("--split-column", default="Split")
    options = parser.parse_args()
    if options.threads < 1:
        parser.error("--threads must be positive")
    audit(options)
