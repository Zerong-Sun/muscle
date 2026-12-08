"""Attach condition/sequence support to frozen predictions and score received blind outcomes."""

from __future__ import annotations

import argparse
import json
import math
from collections import defaultdict
from pathlib import Path
from statistics import fmean

from audit_homology import ALPHABET, ENCODE_UNKNOWN, aligner
from audit_prospective import (
    CASE_FIELDS,
    COHORT_FIELDS,
    LOCKED_ENZYME_ENDPOINT,
    RESULT_FIELDS,
    audit,
    by_case,
    checked_bytes,
    read_rows,
)
from build_report_views import digest
from verify_dataset import require

TASK, UNIT = LOCKED_ENZYME_ENDPOINT


def nearest_chain(sequence, references):
    """Use the development split's BLOSUM62 alignment and bidirectional coverage rule."""
    query = sequence.translate(ENCODE_UNKNOWN)
    matches = []
    for chain_hash, raw in references:
        ref = raw.translate(ENCODE_UNKNOWN)
        length = max(len(query), len(ref))
        if 100 * min(len(query), len(ref)) < 80 * length:
            continue
        alignment = aligner().align(query, ref)[0]
        paired = identical = 0
        for (start, end), (other, stop) in zip(*alignment.aligned, strict=True):
            paired += int(end - start)
            identical += sum(
                a == b and a in ALPHABET
                for a, b in zip(query[start:end], ref[other:stop], strict=True)
            )
        if 100 * paired >= 80 * length:
            matches.append((identical / paired, paired / length, chain_hash, paired, len(ref)))
    if not matches:
        return None
    identity, _, nearest, paired, other_length = max(matches)
    return {
        "training_chain_sha256": nearest,
        "identity": identity,
        "query_coverage": paired / len(query),
        "training_coverage": paired / other_length,
    }


def external_support(artifact, views, cases, chains):
    from mac_training_baselines import read_table
    from mac_training_lock import load_score_inputs, prospective_chains, read_json

    model = read_json(artifact)
    manifest = views / "views_manifest.json"
    require(model["views_manifest_sha256"] == digest(manifest), "Training view does not match lock")
    lock = read_json(artifact.with_name("lock_manifest.json"))
    require(
        lock["models"][model["model"]]["model_sha256"] == digest(artifact), "Model hash mismatch"
    )
    manifest = read_json(manifest)
    training = [
        row
        for row in read_table(views, "observations.csv", manifest)
        if row["model_eligible"] == "true" and row["task_id"] == TASK and row["unit"] == UNIT
    ]
    ids = {row["construct_id"] for row in training}
    references = {}
    for row in read_table(views, "constructs.csv", manifest):
        if row["construct_id"] in ids:
            for chain in json.loads(row["chains_json"]):
                references[chain["sequence_sha256"]] = chain["sequence"]
    case_rows = load_score_inputs(cases)
    case_chains = prospective_chains(chains, case_rows)
    alignments = {}
    for chain_rows in case_chains.values():
        for chain in chain_rows:
            fingerprint = chain["sequence_sha256"]
            if fingerprint not in alignments:
                alignments[fingerprint] = nearest_chain(chain["sequence"], references.items())
    ranges = model["observed_exposure_ranges"]
    support = []
    for row in case_rows:
        flag = {}
        for field, limits in ranges.items():
            if not row[field]:
                flag[field] = "case_value_missing"
            elif limits is None:
                flag[field] = "training_values_missing"
            else:
                value = float(row[field])
                require(math.isfinite(value), f"{row['case_id']}: invalid {field}")
                flag[field] = (
                    "within_marginal_range" if limits[0] <= value <= limits[1] else "outside"
                )
        support.append(
            {
                "case_id": row["case_id"],
                "condition_id": row["condition_id"],
                "condition_support": flag,
                "nearest_training_sequence_by_chain": [
                    {
                        "sequence_sha256": c["sequence_sha256"],
                        "closest": alignments[c["sequence_sha256"]],
                    }
                    for c in case_chains[row["construct_id"]]
                ],
            }
        )
    return {
        "model_sha256": digest(artifact),
        "scoring_cases_sha256": digest(cases),
        "scoring_chains_sha256": digest(chains),
        "endpoint": TASK,
        "training_observations": len(training),
        "training_studies": model["training_studies"],
        "structure_mode": "sequence_and_condition_or_condition_only",
        "cases": support,
    }


def score_outcomes(snapshot, plan_dir, model):
    record = audit(snapshot, plan_dir, model)
    artifact = json.loads(checked_bytes(model, record["declared_model_sha256"]))
    require(
        artifact["task_id"] == TASK and artifact["unit"] == UNIT,
        "The registered model must use the approved endpoint and unit",
    )
    require(
        record["development_manifest_sha256"] == artifact["development_manifest_sha256"],
        "Registered model was frozen on a different development snapshot",
    )
    checked_bytes(plan_dir / "registration.json", record["registration_file_sha256"])
    if "model_lock_manifest_sha256" in record:
        checked_bytes(model.with_name("lock_manifest.json"), record["model_lock_manifest_sha256"])
    if "results_manifest_sha256" in record:
        checked_bytes(plan_dir / "results_manifest.json", record["results_manifest_sha256"])
    fingerprints = record["checked_file_sha256"]
    cohort = by_case(
        read_rows(
            "cohort.csv",
            checked_bytes(plan_dir / "cohort.csv", fingerprints["cohort.csv"]),
            COHORT_FIELDS,
        ),
        "cohort",
    )
    require(
        all((row["task_id"], row["unit"]) == LOCKED_ENZYME_ENDPOINT for row in cohort.values()),
        "Every registered case must use the approved endpoint and unit",
    )
    record["endpoint"] = TASK
    record["aggregation"] = "errors in percentage points, grouped by registered family"
    if record["status"] != "consistency_checks_passed":
        return record
    predictions = by_case(
        read_rows(
            "predictions.csv",
            checked_bytes(plan_dir / "predictions.csv", fingerprints["predictions.csv"]),
            (*CASE_FIELDS, "prediction"),
        ),
        "predictions",
    )
    results = read_rows(
        "results.csv",
        checked_bytes(plan_dir / "results.csv", fingerprints["results.csv"]),
        RESULT_FIELDS,
    )
    errors = defaultdict(list)
    point_errors = defaultdict(list)
    for row in results:
        if row["outcome_status"] != "measured" or row["label_kind"] == "qualitative":
            continue
        prediction = float(predictions[row["case_id"]]["prediction"])
        family = cohort[row["case_id"]]["family_id"]
        if row["label_kind"] == "point":
            lo = hi = float(row["value"])
            point_errors[family].append(abs(prediction - lo))
        else:
            lo = float(row["lower"]) if row["lower"] else -math.inf
            hi = float(row["upper"]) if row["upper"] else math.inf
        errors[family].append(abs(prediction - min(max(prediction, lo), hi)))
    record["per_family_metrics"] = {
        family: {
            "count": len(err),
            "interval_mae_pp": fmean(err),
            "interval_rmse_pp": math.sqrt(fmean(value * value for value in err)),
            "point_rows": len(point_errors[family]),
            "point_mae_pp": fmean(point_errors[family]) if point_errors[family] else None,
        }
        for family, err in sorted(errors.items())
    }
    record["family_macro_interval_mae_pp"] = fmean(map(fmean, errors.values())) if errors else None
    record["pooled_interval_mae_pp"] = (
        fmean(x for g in errors.values() for x in g) if errors else None
    )
    record["quantitative_families_in_primary_endpoint"] = len(errors)
    record["quantitative_family_floor_met"] = len(errors) >= 3
    return record


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="action", required=True)
    support = sub.add_parser("support")
    for name in ("artifact", "views", "cases", "chains", "output"):
        support.add_argument(name, type=Path)
    score = sub.add_parser("score")
    for name in ("snapshot", "plan_dir", "model", "output"):
        score.add_argument(name, type=Path)
    args = parser.parse_args()
    result = (
        external_support(args.artifact, args.views, args.cases, args.chains)
        if args.action == "support"
        else score_outcomes(args.snapshot, args.plan_dir, args.model)
    )
    require(not args.output.exists(), "Choose a new report path")
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("x", encoding="utf-8") as output:
        json.dump(result, output, indent=2, allow_nan=False)
        output.write("\n")
