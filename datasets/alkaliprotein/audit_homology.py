"""Audit retrospective train/test separation at three full-chain identity thresholds."""

import argparse
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
import csv
from functools import lru_cache
from hashlib import file_digest
from itertools import combinations
import json
from pathlib import Path

from verify_dataset import verify

THRESHOLDS = (30, 40, 50)
MIN_COVERAGE = 80
ENCODE_UNKNOWN = str.maketrans({aa: "X" for aa in "BJOUZ"})
ALPHABET = frozenset("ACDEFGHIKLMNPQRSTVWY")
EDGE_COLUMNS = (
    "left_hash", "right_hash", "left_group", "right_group",
    "identical_residues", "paired_residues", "left_length", "right_length",
)
FOLD_COLUMNS = (
    "identity_threshold_pct", "fold_id", "protocol", "held_out", "observation_id",
    "assignment", "scorable", "evidence_group", "homology_component",
)
EXCLUSION_COLUMNS = ("identity_threshold_pct", "fold_id", "evidence_group", "homology_component")


@lru_cache(maxsize=1)
def aligner():
    from Bio.Align import PairwiseAligner, substitution_matrices

    return PairwiseAligner(
        mode="global",
        substitution_matrix=substitution_matrices.load("BLOSUM62"),
        open_gap_score=-10,
        extend_gap_score=-0.5,
    )


def align_pair(pair):
    left, right = pair
    left_hash, a, left_group = left
    right_hash, b, right_group = right
    a, b = a.translate(ENCODE_UNKNOWN), b.translate(ENCODE_UNKNOWN)
    answer = aligner().align(a, b)[0]
    paired_residues = 0
    identical_residues = 0
    for (i, j), (k, l) in zip(*answer.aligned, strict=True):
        paired_residues += int(j - i)
        identical_residues += sum(
            x == y and x in ALPHABET for x, y in zip(a[i:j], b[k:l], strict=True)
        )
    if (100 * paired_residues < MIN_COVERAGE * max(len(a), len(b))
            or 100 * identical_residues < min(THRESHOLDS) * paired_residues):
        return None
    return dict(zip(EDGE_COLUMNS, (
        left_hash, right_hash, left_group, right_group, int(identical_residues),
        paired_residues, len(a), len(b),
    ), strict=True))


def candidate_pairs(chains, group_by_construct):
    sequences = {}
    for row in chains:
        key = row["sequence_sha256"]
        sequences[key] = key, row["sequence"], group_by_construct[row["construct_id"]]
    for left, right in combinations(sorted(sequences.values()), 2):
        if left[2] == right[2]:
            continue
        small, large = sorted((len(left[1]), len(right[1])))
        if 100 * small >= MIN_COVERAGE * large:
            yield left, right


def summarize_folds(tables, edges, threshold, domain_links=()):
    splits = {row["observation_id"]: row["evidence_group"] for row in tables["splits"]}
    components = {group: group for group in set(splits.values())}

    def root(group):
        while components[group] != group:
            components[group] = components[components[group]]
            group = components[group]
        return group

    def connect(left, right):
        a, b = sorted((root(left), root(right)))
        components[b] = a

    for link in domain_links:
        connect(link["left_group"], link["right_group"])

    qualifying = 0
    for edge in edges:
        if 100 * edge["identical_residues"] >= threshold * edge["paired_residues"]:
            connect(edge["left_group"], edge["right_group"])
            qualifying += 1

    observations = {row["observation_id"]: row for row in tables["observations"]}
    folds = defaultdict(list)
    for row in tables["development_folds"]:
        folds[row["fold_id"]].append(row)

    affected = []
    assignments = []
    exclusions = []
    scorable_before = 0
    scorable_after = 0
    for fold_id, fold in sorted(folds.items()):
        test = [row for row in fold if row["assignment"] == "test"]
        train = [row for row in fold if row["assignment"] == "train"]
        test_components = {root(splits[row["observation_id"]]) for row in test}
        moves = set()
        retained_studies = defaultdict(set)
        for member in train:
            row_id = member["observation_id"]
            if root(splits[row_id]) in test_components:
                moves.add(row_id)
                continue
            row = observations[row_id]
            retained_studies[row["task_id"], row["unit"], row["domain"]].add(row["study_id"])
        excluded_groups = sorted(group for group in components if root(group) in test_components)
        exclusions.extend({
            "identity_threshold_pct": threshold,
            "fold_id": fold_id,
            "evidence_group": group,
            "homology_component": root(group),
        } for group in excluded_groups)
        for member in fold:
            row_id = member["observation_id"]
            observation = observations[row_id]
            task = (observation["task_id"], observation["unit"], observation["domain"])
            assignments.append({
                **member,
                "identity_threshold_pct": threshold,
                "assignment": "excluded_homology_component" if row_id in moves else member["assignment"],
                "scorable": str(len(retained_studies[task]) >= 2).lower(),
                "evidence_group": splits[row_id],
                "homology_component": root(splits[row_id]),
            })
        before = any(row["scorable"] == "true" for row in test)
        after = any(
            len(retained_studies[row["task_id"], row["unit"], row["domain"]]) >= 2
            for row in (observations[r["observation_id"]] for r in test)
        )
        scorable_before += before
        scorable_after += after
        if moves:
            affected.append({
                "fold_id": fold_id,
                "protocol": fold[0]["protocol"],
                "held_out": fold[0]["held_out"],
                "train_rows_to_exclude": sorted(moves),
                "test_scorable_after": after,
            })
    summary = {
        "identity_threshold_pct": threshold,
        "cross_group_sequence_edges": qualifying,
        "evidence_groups_before": len(components),
        "evidence_groups_after": len({root(g) for g in components}),
        "folds_total": len(folds),
        "affected_folds": affected,
        "scorable_folds_before": scorable_before,
        "scorable_folds_after": scorable_after,
    }
    return summary, assignments, exclusions


def write_csv(path, columns, rows):
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def audit(snapshot, destination, workers, pfam_dir=None):
    from Bio import __version__ as biopython_version

    tables = verify(snapshot)
    groups = {row["observation_id"]: row["evidence_group"] for row in tables["splits"]}
    group_by_construct = {
        row["construct_id"]: groups[row["observation_id"]] for row in tables["observations"]
    }
    pairs = list(candidate_pairs(tables["chains"], group_by_construct))
    with ProcessPoolExecutor(max_workers=workers) as executor:
        edges = [result for result in executor.map(align_pair, pairs, chunksize=48) if result]
    destination.mkdir(parents=True, exist_ok=True)
    write_csv(destination / "homology_edges.csv", EDGE_COLUMNS, edges)
    output_files = ["homology_edges.csv", "homology_fold_assignments.csv", "homology_exclusion_groups.csv"]
    domain_links = []
    pfam_audit = {}
    if pfam_dir:
        from audit_pfam import HIT_COLUMNS, LINK_COLUMNS, pfam_overlap

        hits, domain_links, pfam_audit = pfam_overlap(
            tables["chains"], group_by_construct, pfam_dir, workers,
        )
        write_csv(destination / "pfam_hits.csv", HIT_COLUMNS, hits)
        write_csv(destination / "pfam_domain_links.csv", LINK_COLUMNS, domain_links)
        output_files.extend(("pfam_hits.csv", "pfam_domain_links.csv"))
    summaries = []
    assignments = []
    exclusions = []
    for threshold in THRESHOLDS:
        summary, assignment_rows, exclusion_rows = summarize_folds(tables, edges, threshold, domain_links)
        summaries.append(summary)
        assignments.extend(assignment_rows)
        exclusions.extend(exclusion_rows)
    write_csv(destination / "homology_fold_assignments.csv", FOLD_COLUMNS, assignments)
    write_csv(destination / "homology_exclusion_groups.csv", EXCLUSION_COLUMNS, exclusions)
    with (snapshot / "manifest.json").open("rb") as handle:
        input_hash = file_digest(handle, "sha256").hexdigest()
    output_hashes = {}
    for name in output_files:
        with (destination / name).open("rb") as handle:
            output_hashes[name] = file_digest(handle, "sha256").hexdigest()
    result = {
        "snapshot_manifest_sha256": input_hash,
        "homology_edges_sha256": output_hashes["homology_edges.csv"],
        "table_sha256": output_hashes,
        "method": "Global BLOSUM62; gaps -10/-0.5; identity over paired residues",
        "biopython_version": biopython_version,
        "mutual_min_chain_coverage_pct": MIN_COVERAGE,
        "distinct_chain_sequences": len({row["sequence_sha256"] for row in tables["chains"]}),
        "eligible_cross_group_pairs_aligned": len(pairs),
        "thresholds": summaries,
        **({"targeted_pfam": pfam_audit} if pfam_audit else {}),
    }
    (destination / "homology_audit.json").write_text(
        json.dumps(result, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
    )
    print(f"Aligned {len(pairs):,} cross-group pairs, retained {len(edges):,} edges.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("snapshot", type=Path)
    parser.add_argument("destination", type=Path)
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--pfam-dir", type=Path, help="Folder containing the pinned targeted Pfam HMMs")
    args = parser.parse_args()
    audit(args.snapshot, args.destination, args.workers, args.pfam_dir)
