"""Derive fold-safe residual activity sensitivity data from reviewed reference chains."""

import argparse
import csv
import json
import math
import re
import subprocess
from collections import Counter, defaultdict
from hashlib import sha256
from itertools import combinations
from pathlib import Path
from tempfile import TemporaryDirectory

from audit_pfam import HIT_COLUMNS, pfam_overlap
from build_dataset import digest
from build_report_views import write_table
from mac_training_baselines import AMINO_ACIDS, label_interval, read_table, sequence_features
from mac_training_views import RESIDUAL, connected_groups
from verify_dataset import require

ENDPOINT = (RESIDUAL, "enzyme", "percent", "same_construct_untreated")
ENDPOINT_FIELDS = ("task_id", "domain", "unit", "denominator")
EXPOSURE_FIELDS = ("exposure_ph", "exposure_temperature_c", "exposure_duration_h")
CHAIN_FIELDS = (
    "construct_id",
    "chain_id",
    "sequence_sha256",
    "sequence",
    "chain_role",
    "copy_number",
)
GROUP_FIELDS = (
    "study_id",
    "source_id",
    "family_id",
    "parent_id",
    "evidence_group",
    "exact_construct_group",
    "exact_chain_group",
    "homology_group_30",
    "joint_group_30",
    "patent_family_id",
    "patent_document_id",
    "experiment_series_id",
)
IDENTITY = 0.30
COVERAGE = 0.75
EVALUE = 0.001
MAX_SEQS = 1000
OMIT = re.compile(r"(?:^|_)conflict(?:_|$)|^joint_heat_", re.IGNORECASE)


def activity_rows(observations, registered):
    a_rows, b_rows, skipped = [], [], Counter()
    for row in observations:
        if tuple(row[key] for key in ENDPOINT_FIELDS) != ENDPOINT:
            continue
        registry = registered[row["observation_id"]]
        if row["model_eligible"] == "true":
            require(registry["evidence_layer"] == "A", "Strict endpoint row absent from A registry")
            a_rows.append(row)
            continue
        if row["sequence_status"] != "reference_only":
            skipped["not_reference_only"] += 1
            continue
        if row["evidence_role"] not in {"candidate", "auxiliary"} or row["duplicate_of"]:
            skipped["conflict_or_duplicate"] += 1
            continue
        if (
            registry["evidence_layer"] != "B"
            or registry["training_use"] != "reference_sensitivity_candidate"
        ):
            skipped["not_B_sensitivity"] += 1
            continue
        if row["label_kind"] not in {"point", "interval", "left_censored", "right_censored"}:
            skipped["nonquantitative_label"] += 1
            continue
        source = json.loads(row["measurement_json"] or "{}").get("source_evidence_type") or ""
        if OMIT.search(source):
            skipped["conflicting_or_explicit_joint_heat_measurement"] += 1
            continue
        if not all(row[k] for k in EXPOSURE_FIELDS):
            skipped["incomplete_exposure"] += 1
            continue
        ph, temp, time = (float(row[k]) for k in EXPOSURE_FIELDS)
        if not all(map(math.isfinite, (ph, temp, time))) or ph <= 7 or time <= 0:
            skipped["invalid_or_nonalkaline_exposure"] += 1
            continue
        bounds = label_interval(row)
        require(
            not any(math.isnan(bound) for bound in bounds) and any(map(math.isfinite, bounds)),
            f"No usable activity bound for {row['observation_id']}",
        )
        b_rows.append(row)
    return a_rows, b_rows, skipped


def collect_chains(rows, constructs):
    by_construct = {}
    for cid in sorted({row["construct_id"] for row in rows}):
        parts = json.loads(constructs[cid]["chains_json"])
        require(parts, f"Missing recorded chains for {cid}")
        for part in parts:
            sequence = part["sequence"]
            require(
                sequence and not set(sequence) - set(AMINO_ACIDS), f"Invalid alphabet for {cid}"
            )
            require(
                part["construct_id"] == cid, f"Chain points to a different construct than {cid}"
            )
            require(
                sha256(sequence.encode("ascii")).hexdigest() == part["sequence_sha256"],
                f"Sequence digest mismatch for {cid}",
            )
        by_construct[cid] = parts
    return by_construct


def search_chains(sequences, mmseqs, threads):
    """Find A–B and B–B edges. B-only bridges can invalidate an indirect B fit."""
    with TemporaryDirectory(prefix="alkali-reference-mmseqs-") as temporary:
        directory = Path(temporary)
        fasta, hits = directory / "chains.fasta", directory / "hits.tsv"
        fasta.write_text(
            "".join(f">{digest}\n{sequence}\n" for digest, sequence in sorted(sequences.items())),
            encoding="ascii",
        )
        subprocess.run(
            [
                str(mmseqs),
                "easy-search",
                str(fasta),
                str(fasta),
                str(hits),
                str(directory / "work"),
                "--search-type",
                "1",
                "--min-seq-id",
                str(IDENTITY),
                "--cov-mode",
                "0",
                "-c",
                str(COVERAGE),
                "-e",
                str(EVALUE),
                "-s",
                "7.5",
                "--alignment-mode",
                "3",
                "--max-seqs",
                str(MAX_SEQS),
                "--threads",
                str(threads),
                "--format-output",
                "query,target,fident,qcov,tcov,evalue",
                "--remove-tmp-files",
                "1",
                "-v",
                "1",
            ],
            check=True,
        )
        accepted = {}
        with hits.open(newline="", encoding="ascii") as stream:
            for query, target, ident, qcov, tcov, evalue in csv.reader(stream, delimiter="\t"):
                if query == target:
                    continue
                identity, left_cov, right_cov, expect = map(float, (ident, qcov, tcov, evalue))
                if identity < IDENTITY or min(left_cov, right_cov) < COVERAGE or expect > EVALUE:
                    continue
                if query > target:
                    query, target, left_cov, right_cov = target, query, right_cov, left_cov
                pair = (query, target)
                current = (expect, -identity, -min(left_cov, right_cov))
                if pair not in accepted or current < accepted[pair][0]:
                    accepted[pair] = (
                        current,
                        {
                            "left_hash": query,
                            "right_hash": target,
                            "identity": identity,
                            "left_coverage": left_cov,
                            "right_coverage": right_cov,
                            "evalue": expect,
                        },
                    )
    return [accepted[key][1] for key in sorted(accepted)]


def relationship_groups(rows, groups, chains, mmseqs, pfam_dir, threads):
    links = defaultdict(set)

    def link(members, reason):
        for left, right in combinations(sorted(set(members)), 2):
            links[left, right].add(reason)

    by_field = defaultdict(set)
    for row in rows:
        group = groups[row["observation_id"]]
        for field in GROUP_FIELDS:
            if group[field]:
                by_field[field, group[field]].add(row["construct_id"])
    for (field, _), members in by_field.items():
        link(members, field)

    sequences, by_hash = {}, defaultdict(set)
    for cid, parts in chains.items():
        for part in parts:
            sequences[part["sequence_sha256"]] = part["sequence"]
            by_hash[part["sequence_sha256"]].add(cid)
    require(len(sequences) <= MAX_SEQS, "Raise MMseqs max-seqs to preserve the full local search")
    for members in by_hash.values():
        link(members, "exact_chain_sha256")
    homology = search_chains(sequences, mmseqs, threads)
    for pair in homology:
        link(by_hash[pair["left_hash"]] | by_hash[pair["right_hash"]], "mmseqs_full_chain")

    all_chains = [chain for parts in chains.values() for chain in parts]
    hits, _, pfam_info = pfam_overlap(all_chains, {cid: cid for cid in chains}, pfam_dir, threads)
    by_profile = defaultdict(set)
    for hit in hits:
        by_profile[hit["profile"]].update(by_hash[hit["chain_sha256"]])
    for profile, members in by_profile.items():
        link(members, f"shared_domain_{profile}")

    components = connected_groups(sorted(chains), list(links), "ref")
    return components, links, homology, hits, pfam_info


def build(views, registry, output, mmseqs, pfam_dir, threads):
    views_path = views / "views_manifest.json"
    registry_path = registry / "manifest.json"
    views_manifest = json.loads(views_path.read_text(encoding="utf-8"))
    registry_manifest = json.loads(registry_path.read_text(encoding="utf-8"))
    require(
        registry_manifest["frozen_views_manifest_sha256"] == digest(views_path),
        "Reference registry belongs to different frozen views",
    )
    observations = read_table(views, "observations.csv", views_manifest)
    registered = {
        r["observation_id"]: r
        for r in read_table(registry, "evidence_views.csv", registry_manifest)
    }
    groups = {
        r["observation_id"]: r for r in read_table(views, "source_groups.csv", views_manifest)
    }
    constructs = {r["construct_id"]: r for r in read_table(views, "constructs.csv", views_manifest)}
    strict, reference, omitted = activity_rows(observations, registered)
    require(strict and reference, "Need strict and reference observations to build exclusions")
    chains = collect_chains(strict + reference, constructs)
    components, links, homology, hits, pfam_info = relationship_groups(
        strict + reference,
        groups,
        chains,
        mmseqs,
        pfam_dir,
        threads,
    )
    envelope = {
        field: [min(float(r[field]) for r in strict), max(float(r[field]) for r in strict)]
        for field in EXPOSURE_FIELDS
    }
    pairs = []
    reference_rows = []
    for row in sorted(reference, key=lambda r: r["observation_id"]):
        cid = row["construct_id"]
        within = all(lo <= float(row[field]) <= hi for field, (lo, hi) in envelope.items())
        reference_rows.append(
            dict(
                row,
                reference_group_id=components[cid],
                within_frozen_a_exposure_envelope=str(within).lower(),
            )
        )
        for held in sorted(strict, key=lambda r: r["observation_id"]):
            strict_cid = held["construct_id"]
            if components[cid] != components[strict_cid]:
                continue
            if cid == strict_cid:
                reasons = ["same_construct"]
            else:
                reasons = sorted(
                    links.get(tuple(sorted((cid, strict_cid))), {"transitive_component"})
                )
            pairs.append(
                {
                    "reference_observation_id": row["observation_id"],
                    "strict_observation_id": held["observation_id"],
                    "reference_group_id": components[cid],
                    "reasons": ";".join(reasons),
                }
            )

    reference_ids = {row["construct_id"] for row in reference_rows}
    reference_chains = [
        {k: part[k] for k in CHAIN_FIELDS}
        for cid in sorted(reference_ids)
        for part in sorted(chains[cid], key=lambda p: p["chain_id"])
    ]
    output.mkdir(parents=True, exist_ok=True)
    names = {
        "training_observations.csv": (tuple(reference_rows[0]), reference_rows),
        "reference_chains.csv": (CHAIN_FIELDS, reference_chains),
        "excluded_pairs.csv": (
            ("reference_observation_id", "strict_observation_id", "reference_group_id", "reasons"),
            pairs,
        ),
        "homology_edges.csv": (
            ("left_hash", "right_hash", "identity", "left_coverage", "right_coverage", "evalue"),
            homology,
        ),
        "pfam_hits.csv": (HIT_COLUMNS, hits),
    }
    with TemporaryDirectory(prefix=".alkali-reference-", dir=output) as temporary:
        stage = Path(temporary)
        tables = {
            name: write_table(stage, name, fields, rows) for name, (fields, rows) in names.items()
        }
        physchem = stage / "reference_physchem.json"
        physchem.write_text(
            json.dumps(
                {cid: sequence_features(chains[cid]) for cid in sorted(reference_ids)}, indent=2
            )
            + "\n",
            encoding="utf-8",
        )
        manifest = {
            "views_manifest_sha256": digest(views_path),
            "registry_manifest_sha256": digest(registry_path),
            "endpoint": dict(zip(ENDPOINT_FIELDS, ENDPOINT, strict=True)),
            "usage": "Auxiliary B labels are for sensitivity fits only. Exclude every B row paired "
            "with any held A row in both outer and inner folds. Keep strict targets unchanged.",
            "strict_rows": len(strict),
            "reference_rows": len(reference_rows),
            "reference_studies": len({r["study_id"] for r in reference_rows}),
            "frozen_a_exposure_envelope_descriptive_only": envelope,
            "omissions": dict(sorted(omitted.items())),
            "mmseqs": subprocess.check_output([str(mmseqs), "version"], text=True).strip(),
            "homology": {
                "min_identity": IDENTITY,
                "min_bidirectional_coverage": COVERAGE,
                "max_evalue": EVALUE,
                "min_sensitivity": 7.5,
                "max_candidates": MAX_SEQS,
            },
            "pfam_audit": pfam_info,
            "tables": tables,
            "reference_physchem_sha256": digest(physchem),
        }
        (stage / "manifest.json").write_text(
            json.dumps(manifest, indent=2) + "\n", encoding="utf-8"
        )
        for name in (*tables, physchem.name, "manifest.json"):
            (stage / name).replace(output / name)
    return manifest


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("views", "registry", "output", "mmseqs", "pfam-dir"):
        parser.add_argument(f"--{key}", type=Path, required=True)
    parser.add_argument("--threads", type=int, default=4)
    args = parser.parse_args()
    if args.threads < 1:
        parser.error("--threads must be positive")
    result = build(args.views, args.registry, args.output, args.mmseqs, args.pfam_dir, args.threads)
    exclusions = result["tables"]["excluded_pairs.csv"]["rows"]
    print(f"{result['reference_rows']} B rows, {exclusions} exclusions")


if __name__ == "__main__":
    main()
