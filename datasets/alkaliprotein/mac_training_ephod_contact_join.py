"""Join checked public EpHod pHopt and pHenv contact audits without exporting chain IDs."""

import argparse
import csv
import hashlib
import json
import math
from pathlib import Path

from mac_training_baselines import read_table
from mac_training_ephod import PHOPT_MD5
from mac_training_ephod_import import digest, read_fasta
from mac_training_phenv_audit import FULL_COVERAGE, RELEASE_MD5
from verify_dataset import require

TASKS = (
    "enzyme_residual_activity_after_alkali",
    "enzyme_residual_activity_after_alkali_heat",
)
ELIGIBILITY_FIELDS = ("construct_id", "study_id", "family_id", "task_id", "sequence_sha256")
THRESHOLDS = {
    "exact": None,
    "identity_ge_30pct": 0.3,
    "identity_ge_50pct": 0.5,
    "identity_ge_80pct": 0.8,
}
SCOPES = ("training", "all")


def read_json(path):
    return json.loads(path.read_text(encoding="utf-8"))


def read_csv(path):
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle))


def verify_release(path, expected_md5):
    native = hashlib.md5(usedforsecurity=False)
    fingerprint = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            native.update(block)
            fingerprint.update(block)
    require(native.hexdigest() == expected_md5, f"{path}: publisher MD5 differs")
    return {"publisher_md5": expected_md5, "sha256": fingerprint.hexdigest()}


def verified_cohort(views, manifest, fasta, eligible):
    chains = {
        row["construct_id"]: json.loads(row["chains_json"])
        for row in read_table(views, "constructs.csv", manifest)
    }
    expected, query = {}, {}
    for row in read_table(views, "observations.csv", manifest):
        if row["model_eligible"] != "true" or row["task_id"] not in TASKS:
            continue
        records = chains[row["construct_id"]]
        if len(records) != 1:
            continue
        (chain,) = records
        sequence = chain["sequence"]
        if chain["copy_number"] not in ("", "1") or not 0 < len(sequence) <= 1022:
            continue
        sha = chain["sequence_sha256"]
        expected[row["observation_id"]] = dict(row, sequence_sha256=sha)
        query[sha] = sequence
    require(
        query == read_fasta(fasta) and len(query) == 39,
        "FASTA input differs from the frozen eligible 39-chain EpHod study cohort",
    )
    checked = {}
    for row in read_csv(eligible):
        oid = row["observation_id"]
        require(
            oid in expected
            and oid not in checked
            and all(row[key] == expected[oid][key] for key in ELIGIBILITY_FIELDS),
            "EpHod eligible observation differs from frozen views",
        )
        checked[oid] = expected[oid]
    require(checked.keys() == expected.keys(), "EpHod eligible observations are incomplete")
    return query, list(checked.values())


def parse_exact(value):
    value = value.casefold()
    require(value in ("0", "1", "true", "false"), "Unexpected value for exact contact")
    return value in ("1", "true")


def contact_table(path, query, *, training_column, length_column):
    contacts = {}
    for row in read_csv(path):
        sha = row["sequence_sha256"]
        require(
            sha in query and sha not in contacts and int(row[length_column]) == len(query[sha]),
            "Contact audit has an unknown/repeated chain or incompatible length",
        )
        record = {}
        for scope, suffix in (("training", training_column), ("all", "all")):
            exact = parse_exact(row[f"exact_{suffix}"])
            raw = row[f"max_identity_{suffix}"]
            identity = float(raw) if raw else None
            require(
                identity is None or (math.isfinite(identity) and 0 <= identity <= 1),
                "Contact identity must be finite and between zero and one",
            )
            require(not exact or identity == 1, "Exact chain contact requires identity 1")
            record[scope] = exact, identity
        tx, t = record["training"]
        ax, a = record["all"]
        require(
            (not tx or ax) and (t is None or a is not None and a >= t),
            "Reported official-training contact is not contained in all partitions",
        )
        contacts[sha] = record
    require(contacts.keys() == query.keys(), "Contact audit and frozen query coverage differ")
    return contacts


def subcohort(rows, chains):
    counts = {}
    for task in TASKS:
        selection = [r for r in rows if r["task_id"] == task and r["sequence_sha256"] in chains]
        counts[task] = {
            "observations": len(selection),
            "studies": len({r["study_id"] for r in selection}),
            "constructs": len({r["construct_id"] for r in selection}),
            "chains": len({r["sequence_sha256"] for r in selection}),
        }
    return counts


def detected(contacts, scope, threshold):
    return {
        sha
        for sha, record in contacts.items()
        if (
            record[scope][0]
            if threshold is None
            else record[scope][1] is not None and record[scope][1] >= threshold
        )
    }


def summarize(opt, env, observations):
    combined = {}
    query_ids = set(opt)
    for scope in SCOPES:
        combined[scope] = {}
        for name, threshold in THRESHOLDS.items():
            a, b = detected(opt, scope, threshold), detected(env, scope, threshold)
            lower = query_ids - (a | b)
            combined[scope][name] = {
                "phopt_detected_chains": len(a),
                "phenv_detected_chains": len(b),
                "either_source_detected_chains": len(a | b),
                "both_sources_detected_chains": len(a & b),
                "phopt_only_chains": len(a - b),
                "phenv_only_chains": len(b - a),
                "neither_source_detected_chains": len(lower),
                "neither_source_detected_by_task": subcohort(observations, lower),
            }
    return combined


def join(args):
    opt_table = args.ephod / "phopt_contact_by_chain.csv"
    opt_report = args.ephod / "ephod_readiness.json"
    env_table = args.phenv_audit / "phenv_contact_by_chain.csv"
    env_report = args.phenv_audit / "phenv_contact_summary.json"
    fasta = args.ephod / "eligible_enzyme_chains.fasta"
    eligible = args.ephod / "eligible_observations.csv"
    freeze_path = args.views / "views_manifest.json"
    opt_meta, env_meta, manifest = map(read_json, (opt_report, env_report, freeze_path))
    opt_raw = verify_release(args.phopt_reference, PHOPT_MD5)
    env_raw = verify_release(args.phenv_reference, RELEASE_MD5)
    query, rows = verified_cohort(args.views, manifest, fasta, eligible)
    require(
        len(rows) == opt_meta["eligible_observations"]
        and len(query) == opt_meta["eligible_unique_single_chains"]
        and opt_meta["snapshot"] == manifest["snapshot_directory"]
        and opt_meta["phopt_contact_audit"] == "complete"
        and opt_meta["pHopt_source_md5"] == opt_raw["publisher_md5"],
        "pHopt audit source or query counts differ",
    )
    require(
        env_meta["query_sequences"] == len(query)
        and env_meta["reference_md5"] == env_raw["publisher_md5"]
        and env_meta["contact_csv_sha256"] == digest(env_table)
        and env_meta["query_fasta_sha256"] == digest(fasta)
        and env_meta["mmseqs2_protein_search"]["minimum_bidirectional_coverage"] == FULL_COVERAGE,
        "pHenv audit provenance does not match the official source, query or coverage",
    )
    opt = contact_table(opt_table, query, training_column="train", length_column="length")
    env = contact_table(env_table, query, training_column="training", length_column="query_length")
    counts = summarize(opt, env, rows)
    require(
        len(detected(opt, "training", 0.3))
        == opt_meta["chains_with_training_match_identity_ge_30pct"]
        and len(detected(opt, "training", None)) == opt_meta["exact_matches_train"]
        and len(detected(opt, "all", None)) == opt_meta["exact_matches_all"],
        "pHopt audit counts differ from readiness",
    )
    for scope in SCOPES:
        require(
            counts[scope]["exact"]["phenv_detected_chains"]
            == env_meta[f"queries_with_exact_{scope}"],
            "pHenv exact-hit totals differ",
        )
        for name, threshold in THRESHOLDS.items():
            if threshold is not None:
                require(
                    counts[scope][name]["phenv_detected_chains"]
                    == env_meta[f"queries_at_or_above_identity_{scope}"][str(threshold)],
                    "pHenv identity counts differ from the completed audit",
                )
    report = {
        "frozen_snapshot_manifest_sha256": manifest["snapshot_manifest_sha256"],
        "frozen_views_manifest_sha256": digest(freeze_path),
        "eligible_query_fasta_sha256": digest(fasta),
        "eligible_observations_csv_sha256": digest(eligible),
        "sources": {
            "phopt": {
                **opt_raw,
                "contact_csv_sha256": digest(opt_table),
                "audit_summary_sha256": digest(opt_report),
                "method": opt_meta["method"],
            },
            "phenv": {
                **env_raw,
                "contact_csv_sha256": digest(env_table),
                "audit_summary_sha256": digest(env_report),
                "method": env_meta["mmseqs2_protein_search"],
                "reference_rows_by_split": env_meta["reference_rows_by_split"],
                "unsearchable_reference_rows_by_split": env_meta[
                    "unsearchable_reference_rows_by_split"
                ],
            },
        },
        "frozen_query_chains": len(query),
        "observations_by_task": subcohort(rows, query),
        "contact_by_official_partition_scope": counts,
        "definition": "Exact means identical released sequence; identity thresholds use at least "
        "80% coverage in both directions.",
        "interpretation": "Neither-detected counts are conditional on the public audit methods, "
        "reference release, and search cap. They do not establish absence of "
        "pretraining exposure. Catalytic pH and environment pH are auxiliary "
        "labels; this audit does not add alkali-retention observations.",
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("x", encoding="utf-8") as handle:
        handle.write(json.dumps(report, indent=2, allow_nan=False) + "\n")
    print(f"Verified public contact counts for {len(query)} chains and {len(rows)} observations")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("views", "ephod", "phopt-reference", "phenv-audit", "phenv-reference", "output"):
        parser.add_argument(f"--{name}", type=Path, required=True)
    join(parser.parse_args())
