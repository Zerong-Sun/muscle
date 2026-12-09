"""Fit transferable pH features after searching for homologs of the assay cohort."""

import argparse
import csv
import json
import subprocess
from collections import Counter
from hashlib import sha256
from itertools import islice
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from build_dataset import digest
from mac_training_baselines import read_table
from mac_training_phenv_audit import AMBIGUOUS, EVALUE, FULL_COVERAGE, PROTEIN, SENSITIVITY
from register_ephod_phenv import read_rows as read_environment
from register_ephod_phenv import verify_source
from verify_dataset import require

RESIDUES = "ACDEFGHIKLMNPQRSTVWY"
MOTIFS = ("NG", "NS", "NT", "DG", "DS", "DP", "QP", "CC", "DE", "KR")
DESCRIPTOR_NAMES = ("log_length", "charged_balance", *RESIDUES, *MOTIFS)
IDENTITY = 0.30
MAX_CANDIDATES = 20_000
BATCH = 8192
RIDGE = 0.01


def normalized(sequence):
    return sequence.upper().removesuffix("*").translate(AMBIGUOUS)


def descriptors(sequence):
    size = len(sequence)
    counts = {residue: sequence.count(residue) for residue in RESIDUES}
    return [
        np.log1p(size),
        (counts["K"] + counts["R"] - counts["D"] - counts["E"]) / size,
        *(counts[aa] / size for aa in RESIDUES),
        *(sequence.count(motif) / max(size - 1, 1) for motif in MOTIFS),
    ]


def read_phopt(path):
    manifest = json.loads(path.read_text(encoding="utf-8"))
    table = path.parent / manifest["table"]["path"]
    require(digest(table) == manifest["table"]["sha256"], "Prepared pHopt checksum differs")
    with table.open(encoding="utf-8", newline="") as stream:
        for row in csv.DictReader(stream):
            if row["fit_split"] == "training":
                yield (
                    f"r{row['source_row']}",
                    normalized(row["sequence"]),
                    float(row["phopt"]),
                    float(row["sample_weight"]),
                )


def read_phenv(path, selection):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        for index, (split, row) in enumerate(read_environment(stream), start=1):
            if split == selection:
                yield (
                    f"r{index}",
                    normalized(row["Sequence"]),
                    float(row["pHenv"]),
                    float(row["Sample Weight"]),
                )


def assay_chains(views):
    manifest = json.loads((views / "views_manifest.json").read_text(encoding="utf-8"))
    allowed = {
        row["construct_id"]
        for row in read_table(views, "observations.csv", manifest)
        if row["model_eligible"] == "true"
    }
    return {
        chain["sequence_sha256"]: normalized(chain["sequence"])
        for row in read_table(views, "constructs.csv", manifest)
        if row["construct_id"] in allowed
        for chain in json.loads(row["chains_json"])
    }


def search_homologs(records, query, query_sequences, binary, directory, threads):
    fasta = directory / "reference.fasta"
    exact = set()
    total, invalid = 0, 0
    with fasta.open("w", encoding="ascii") as handle:
        for key, sequence, _, _ in records:
            total += 1
            if not PROTEIN.fullmatch(sequence):
                invalid += 1
                continue
            if sequence in query_sequences:
                exact.add(key)
            handle.write(f">{key}\n{sequence}\n")
    hits = directory / "hits.tsv"
    subprocess.run(
        [
            binary,
            "easy-search",
            str(query),
            str(fasta),
            str(hits),
            str(directory / "search"),
            "--search-type",
            "1",
            "-s",
            str(SENSITIVITY),
            "--alignment-mode",
            "3",
            "--min-seq-id",
            str(IDENTITY),
            "--cov-mode",
            "0",
            "-c",
            str(FULL_COVERAGE),
            "-e",
            str(EVALUE),
            "--max-seqs",
            str(MAX_CANDIDATES),
            "--threads",
            str(threads),
            "--split-memory-limit",
            "4G",
            "--format-output",
            "query,target,fident,qcov,tcov",
            "--remove-tmp-files",
            "1",
            "-v",
            "1",
        ],
        check=True,
    )
    homologs = set()
    source_matches = Counter()
    with hits.open(newline="", encoding="ascii") as handle:
        for query_id, target_id, identity, qcov, tcov in csv.reader(handle, delimiter="\t"):
            if float(identity) >= IDENTITY and min(float(qcov), float(tcov)) >= FULL_COVERAGE:
                homologs.add(target_id)
                source_matches[query_id] += 1
    return exact | homologs, {
        "training_rows_before_exclusion": total,
        "invalid_sequence_rows": invalid,
        "exact_matches": len(exact),
        "homolog_matches": len(homologs),
        "search_hits_by_assay_chain": dict(source_matches),
    }


def batches(records, excluded, used_sequences=None):
    rows = (
        (sequence, value, weight)
        for key, sequence, value, weight in records
        if key not in excluded
        and PROTEIN.fullmatch(sequence)
        and np.isfinite(value)
        and np.isfinite(weight)
        and weight > 0
    )
    while group := list(islice(rows, BATCH)):
        sequences, values, weights = zip(*group, strict=True)
        hashes = [sha256(sequence.encode("ascii")).digest() for sequence in sequences]
        if used_sequences is not None:
            present = [index for index, key in enumerate(hashes) if key not in used_sequences]
            if not present:
                continue
        else:
            present = list(range(len(sequences)))
        x = np.array([descriptors(sequences[index]) for index in present])
        yield x, np.array(values)[present], np.array(weights)[present], [hashes[i] for i in present]


def fit(data, dimensions, track_sequences=False):
    sum_weight = 0.0
    sum_y = 0.0
    sum_x = np.zeros(dimensions)
    sum_xx = np.zeros((dimensions, dimensions))
    sum_xy = np.zeros(dimensions)
    rows = 0
    sequences = set()
    for values, labels, weights, hashes in data:
        weighted = values * weights[:, None]
        sum_weight += weights.sum()
        sum_x += weighted.sum(axis=0)
        sum_y += weights @ labels
        sum_xx += values.T @ weighted
        sum_xy += weighted.T @ labels
        rows += len(labels)
        if track_sequences:
            sequences.update(hashes)
    require(rows > dimensions and sum_weight > 0, "Too few auxiliary training observations")
    center = sum_x / sum_weight
    covariance = sum_xx / sum_weight - np.outer(center, center)
    scale = np.sqrt(np.maximum(covariance.diagonal(), 1e-12))
    cross = (sum_xy - sum_y * center) / sum_weight / scale
    coef = np.linalg.solve(covariance / np.outer(scale, scale) + np.eye(dimensions) * RIDGE, cross)
    coef /= scale
    intercept = sum_y / sum_weight - center @ coef
    return {"rows": rows, "coef": coef.tolist(), "intercept": float(intercept)}, sequences


def predict(model, values):
    return values @ np.array(model["coef"]) + model["intercept"]


def with_environment(data, model):
    for x, labels, weights, hashes in data:
        yield np.column_stack((x, predict(model, x))), labels, weights, hashes


def environment_validation(path, model, train_sequences):
    rows, absolute, squared = 0, 0.0, 0.0
    for x, labels, _, _ in batches(read_phenv(path, "validation"), set(), train_sequences):
        error = predict(model, x) - labels
        rows += len(labels)
        absolute += np.abs(error).sum()
        squared += error @ error
    return {"rows": rows, "mae": float(absolute / rows), "rmse": float(np.sqrt(squared / rows))}


def build(views, phopt, phenv, binary, output, threads):
    environmental = json.loads(phenv.read_text(encoding="utf-8"))
    env_csv = phenv.parent / environmental["source_file"]["path_relative_to_manifest"]
    verify_source(env_csv)
    chains = assay_chains(views)
    require(chains, "No eligible assay chains")
    with TemporaryDirectory(prefix="alkali-ephod-transfer-") as temporary:
        directory = Path(temporary)
        query = directory / "assay.fasta"
        query.write_text(
            "".join(f">{key}\n{seq}\n" for key, seq in chains.items()), encoding="ascii"
        )
        assay_sequences = set(chains.values())
        searches, excluded = {}, {}
        for name, records in (
            ("phopt", read_phopt(phopt)),
            ("phenv", read_phenv(env_csv, "training")),
        ):
            search_dir = directory / name
            search_dir.mkdir()
            excluded[name], searches[name] = search_homologs(
                records, query, assay_sequences, binary, search_dir, threads
            )
            print(f"{name}: {len(excluded[name]):,} rows held out for assay similarity", flush=True)
    n = len(DESCRIPTOR_NAMES)
    environment, train_sequences = fit(
        batches(read_phenv(env_csv, "training"), excluded["phenv"]), n, track_sequences=True
    )
    env_metrics = environment_validation(env_csv, environment, train_sequences)
    optimum, _ = fit(batches(read_phopt(phopt), excluded["phopt"]), n)
    combined, _ = fit(
        with_environment(batches(read_phopt(phopt), excluded["phopt"]), environment), n + 1
    )
    print(f"Fitted {environment['rows']:,} pHenv and {optimum['rows']:,} pHopt rows", flush=True)
    output.mkdir(parents=True, exist_ok=True)
    table = output / "ephod_transfer_features.csv"
    x = np.array([descriptors(sequence) for sequence in chains.values()])
    env_pred = predict(environment, x)
    with table.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, lineterminator="\n")
        writer.writerow(("sequence_sha256", "phopt", "phenv", "phopt_with_phenv"))
        writer.writerows(
            zip(
                chains,
                predict(optimum, x),
                env_pred,
                predict(combined, np.column_stack((x, env_pred))),
                strict=True,
            )
        )
    report = {
        "views_manifest_sha256": digest(views / "views_manifest.json"),
        "phopt_manifest_sha256": digest(phopt),
        "phenv_manifest_sha256": digest(phenv),
        "table_sha256": digest(table),
        "assay_chains": len(chains),
        "fit_uses_assay_outcomes": False,
        "search": {
            "min_identity": IDENTITY,
            "bidirectional_coverage": FULL_COVERAGE,
            "evalue_max": EVALUE,
            "prefilter_candidates": MAX_CANDIDATES,
            "sources": searches,
        },
        "descriptor_names": DESCRIPTOR_NAMES,
        "ridge": RIDGE,
        "phopt": optimum,
        "phopt_with_phenv": combined,
        "phenv": environment,
        "phenv_official_validation_with_exact_train_sequences_removed": env_metrics,
    }
    (output / "feature_manifest.json").write_text(
        json.dumps(report, indent=2) + "\n", encoding="utf-8"
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("views", "phopt", "phenv", "mmseqs", "output"):
        parser.add_argument(f"--{name}", type=Path, required=True)
    parser.add_argument("--threads", type=int, default=4)
    args = parser.parse_args()
    build(args.views, args.phopt, args.phenv, args.mmseqs, args.output, args.threads)


if __name__ == "__main__":
    main()
