"""Prepare official EpHod inputs and audit contact with the public pHopt dataset."""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

from audit_homology import ALPHABET, ENCODE_UNKNOWN, aligner
from verify_dataset import verify

ROOT = Path(__file__).resolve().parents[2]
WORK = ROOT / "outputs/alkali-mac-training"
DEFAULT_SNAPSHOT = ROOT / "outputs/alkaliprotein/local-v0.6.2-sequence-review"
PHOPT_MD5 = "d5d0887710e70f2aa5153c15178a6d08"
MIN_COVERAGE = 0.8
REFERENCES = ()
PHOPT_PARTITIONS = {"Training": "train", "Validation": "valid", "Testing": "test"}


def load_reference(path):
    with path.open("rb") as handle:
        md5 = hashlib.file_digest(handle, "md5").hexdigest()
    if md5 != PHOPT_MD5:
        raise ValueError(f"{path} differs from the published Zenodo pHopt file")
    references = defaultdict(set)
    with path.open(newline="", encoding="utf-8-sig") as handle:
        for row in csv.DictReader(handle):
            references[row["Sequence"].strip().upper()].add(PHOPT_PARTITIONS[row["Split"]])
    return tuple(references.items())


def init_worker(references):
    global REFERENCES
    REFERENCES = references


def audit(query):
    chain_hash, original = query
    seq = original.translate(ENCODE_UNKNOWN)
    identical = Counter()
    closest = defaultdict(float)
    pairs = 0
    for raw, partitions in REFERENCES:
        reference = raw.translate(ENCODE_UNKNOWN)
        if min(len(seq), len(reference)) < MIN_COVERAGE * max(len(seq), len(reference)):
            continue
        if raw == original:
            identical.update({"all", *partitions})
        pairs += 1
        alignment = aligner().align(seq, reference)[0]
        paired = matches = 0
        for (start, end), (other_start, other_end) in zip(*alignment.aligned, strict=True):
            paired += int(end - start)
            matches += sum(
                a == b and a in ALPHABET
                for a, b in zip(seq[start:end], reference[other_start:other_end], strict=True)
            )
        if paired < MIN_COVERAGE * max(len(seq), len(reference)):
            continue
        for partition in {"all", *partitions}:
            closest[partition] = max(closest[partition], matches / paired)
    row = {"sequence_sha256": chain_hash, "length": len(seq), "pairs_aligned": pairs}
    for split in ("all", "train", "valid", "test"):
        row[f"exact_{split}"] = int(bool(identical[split]))
        row[f"max_identity_{split}"] = f"{closest[split]:.6f}" if split in closest else ""
    return row


def build_inputs(tables, output):
    chains = defaultdict(list)
    for row in tables["chains"]:
        chains[row["construct_id"]].append(row)
    eligible = []
    seqs = {}
    for row in tables["observations"]:
        if (
            row["candidate_status"] != "direct_full_sequence_candidate"
            or row["evidence_role"] != "direct"
            or row["duplicate_of"]
            or not row["task_id"].startswith("enzyme_residual_activity_after_alkali")
        ):
            continue
        build = chains[row["construct_id"]]
        if len(build) != 1 or build[0]["copy_number"] not in {"", "1"}:
            continue
        chain = build[0]
        seq, digest = chain["sequence"], chain["sequence_sha256"]
        if not 0 < len(seq) <= 1022:
            continue
        if hashlib.sha256(seq.encode()).hexdigest() != digest:
            raise ValueError(f"Sequence hash mismatch for {chain['chain_id']}")
        seqs[digest] = seq
        eligible.append(
            {
                key: row[key]
                for key in ("observation_id", "construct_id", "study_id", "family_id", "task_id")
            }
            | {"sequence_sha256": digest}
        )
    if not eligible:
        raise ValueError("No compatible complete enzyme observations")
    with (output / "eligible_enzyme_chains.fasta").open("w", encoding="ascii") as handle:
        for digest, sequence in sorted(seqs.items()):
            handle.write(f">{digest}\n{sequence}\n")
    with (output / "eligible_observations.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(eligible[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(eligible)
    return eligible, seqs


def main(options):
    options.output.mkdir(parents=True, exist_ok=True)
    tables = verify(options.snapshot)
    eligible, seqs = build_inputs(tables, options.output)
    status = {
        "snapshot": options.snapshot.name,
        "eligible_observations": len(eligible),
        "observations_by_task": Counter(row["task_id"] for row in eligible),
        "eligible_unique_single_chains": len(seqs),
        "maximum_eligible_length": max(map(len, seqs.values())),
        "phopt_contact_audit": "pending",
        "phenv_contact_audit": "pending_official_source",
    }
    if not options.prepare_only:
        references = load_reference(options.phopt)
        partitions = Counter(split for _, values in references for split in values)
        if partitions.keys() != {"train", "valid", "test"}:
            raise ValueError(f"Unexpected pHopt split values: {sorted(partitions)}")
        with ProcessPoolExecutor(
            max_workers=options.workers, initializer=init_worker, initargs=(references,)
        ) as pool:
            rows = list(pool.map(audit, sorted(seqs.items())))
        path = options.output / "phopt_contact_by_chain.csv"
        with path.open("w", newline="", encoding="utf-8") as handle:
            writer = csv.DictWriter(handle, fieldnames=list(rows[0]), lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
        status.update(
            {
                "phopt_contact_audit": "complete",
                "source": "https://zenodo.org/records/14252615",
                "pHopt_source_md5": PHOPT_MD5,
                "pHopt_distinct_sequences": len(references),
                "pHopt_distinct_sequences_by_original_partition": partitions,
                "method": "global BLOSUM62 alignment, minimum 80% coverage on both chains",
                "exact_matches_all": sum(row["exact_all"] for row in rows),
                "exact_matches_train": sum(row["exact_train"] for row in rows),
                "chains_with_training_match_identity_ge_30pct": sum(
                    float(row["max_identity_train"] or 0) >= 0.30 for row in rows
                ),
            }
        )
    (options.output / "ephod_readiness.json").write_text(
        json.dumps(status, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )
    print(json.dumps(status, ensure_ascii=False))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--snapshot", type=Path, default=DEFAULT_SNAPSHOT)
    parser.add_argument("--output", type=Path, default=WORK / "ephod")
    parser.add_argument("--phopt", type=Path, default=WORK / "public-assets/pHopt_data.csv")
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--prepare-only", action="store_true")
    main(parser.parse_args())
