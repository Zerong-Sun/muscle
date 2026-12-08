"""Calibrate and check 90% group prediction intervals for the locked enzyme endpoint."""

import argparse
import json
import math
from collections import Counter
from dataclasses import dataclass
from hashlib import sha256
from pathlib import Path

from audit_prospective import (
    CASE_FIELDS,
    COHORT_FIELDS,
    LOCKED_ENZYME_ENDPOINT,
    POST_FREEZE_PROSPECTIVE,
    RESULT_FIELDS,
    audit,
    by_case,
    check_model_registration,
    checked_bytes,
    read_rows,
    timestamp,
)
from verify_dataset import require

ENDPOINT = LOCKED_ENZYME_ENDPOINT
METHOD = "90pct_group_split_conformal_maximum_upper_absolute_error"


@dataclass
class RegisteredBatch:
    registration: dict
    evidence: dict
    cohort: dict
    predictions: dict
    outcomes: dict


def registered_batch(snapshot, plan, model, role):
    evidence = audit(snapshot, plan, model)
    record = json.loads(
        checked_bytes(plan / "registration.json", evidence["registration_file_sha256"])
    )
    require(record.get("validation_role") == role, f"Expected a pre-registered {role} cohort")
    for field in ("group_sampling_protocol", "independent_group_review_reference"):
        value = record.get(field)
        require(isinstance(value, str) and value.strip(), f"Missing {field}")
    lock = evidence.get("model_lock_manifest_sha256")
    if lock is None:
        lock = check_model_registration(record, POST_FREEZE_PROSPECTIVE, model)
    else:
        checked_bytes(model.with_name("lock_manifest.json"), lock)
    artifact = json.loads(checked_bytes(model, evidence["declared_model_sha256"]))
    require((artifact["task_id"], artifact["unit"]) == ENDPOINT, "Unexpected calibration endpoint")
    fingerprints = evidence["checked_file_sha256"]
    cohort = by_case(
        read_rows(
            "cohort.csv",
            checked_bytes(plan / "cohort.csv", fingerprints["cohort.csv"]),
            (*COHORT_FIELDS, "independent_group_id"),
            blinded=True,
        ),
        "calibration cohort",
    )
    families = {}
    for row in cohort.values():
        group = row["independent_group_id"].strip().casefold()
        require(
            group and families.setdefault(row["family_id"].casefold(), group) == group,
            "Missing independent group or family split across groups",
        )
        require((row["task_id"], row["unit"]) == ENDPOINT, "Unexpected registered endpoint")
        row["independent_group_id"] = group
    predictions = {
        row["case_id"]: float(row["prediction"])
        for row in read_rows(
            "predictions.csv",
            checked_bytes(plan / "predictions.csv", fingerprints["predictions.csv"]),
            (*CASE_FIELDS, "prediction"),
            blinded=True,
        )
    }
    outcomes = {}
    if "results.csv" in fingerprints:
        outcomes = by_case(
            read_rows(
                "results.csv",
                checked_bytes(plan / "results.csv", fingerprints["results.csv"]),
                RESULT_FIELDS,
            ),
            "calibration or evaluation outcomes",
        )
    if "results_manifest_sha256" in evidence:
        checked_bytes(plan / "results_manifest.json", evidence["results_manifest_sha256"])
    return RegisteredBatch(
        record, {**evidence, "model_lock_manifest_sha256": lock}, cohort, predictions, outcomes
    )


def observed_interval(row):
    if row is None or row["outcome_status"] != "measured" or row["label_kind"] == "qualitative":
        return None
    if row["label_kind"] == "point":
        point = float(row["value"])
        return point, point
    lower = float(row["lower"]) if row["lower"] else -math.inf
    upper = float(row["upper"]) if row["upper"] else math.inf
    return lower, upper


def calibration_report(batch):
    scores = {row["independent_group_id"]: 0.0 for row in batch.cohort.values()}
    missing = 0
    measured_at = []
    for case, design in batch.cohort.items():
        outcome = batch.outcomes.get(case)
        interval = observed_interval(outcome)
        if interval is None:
            missing += 1
            continue
        prediction = batch.predictions[case]
        upper_error = max(abs(value - prediction) for value in interval)
        group = design["independent_group_id"]
        scores[group] = max(scores[group], upper_error)
        measured_at.append(timestamp(outcome["measured_at"], "measured_at"))

    # Exact integer form of ceil(0.9 * (number of groups + 1)).
    n = len(scores)
    rank = (9 * (n + 1) + 9) // 10
    radius = None
    if missing:
        status = "calibration_incomplete_outcomes"
    elif rank > n:
        status = "calibration_insufficient_groups"
    else:
        radius = sorted(scores.values())[rank - 1]
        status = "calibrated" if math.isfinite(radius) else "calibration_unbounded_rank"
    return {
        "method": METHOD,
        "status": status,
        "target_coverage": 0.9,
        "endpoint": ENDPOINT[0],
        "unit": ENDPOINT[1],
        "group_sampling_protocol": batch.registration["group_sampling_protocol"],
        "registered_cases": len(batch.cohort),
        "cases_without_quantitative_outcome": missing,
        "independent_groups": n,
        "order_statistic": rank,
        "radius_pp": radius if status == "calibrated" else None,
        "group_upper_error_scores_pp": {
            group: value if not missing and math.isfinite(value) else None
            for group, value in sorted(scores.items())
        },
        "unbounded_groups": None if missing else sum(not math.isfinite(v) for v in scores.values()),
        "calibration_latest_measurement_at": max(measured_at).isoformat() if measured_at else None,
        "registration_sha256": batch.evidence["registration_file_sha256"],
        "development_manifest_sha256": batch.evidence["development_manifest_sha256"],
        "frozen_model_sha256": batch.evidence["declared_model_sha256"],
        "model_lock_manifest_sha256": batch.evidence["model_lock_manifest_sha256"],
        "results_manifest_sha256": batch.evidence.get("results_manifest_sha256"),
        "input_sha256": batch.evidence["checked_file_sha256"],
    }


def calibrate(snapshot, plan, model):
    return calibration_report(registered_batch(snapshot, plan, model, "calibration"))


def verify_separation(calibration, evaluation):
    frozen_inputs = (
        "development_manifest_sha256",
        "declared_model_sha256",
        "model_lock_manifest_sha256",
    )
    require(
        all(calibration.evidence[key] == evaluation.evidence[key] for key in frozen_inputs),
        "Calibration and final test must use the same frozen snapshot and model lock",
    )
    require(
        calibration.registration["group_sampling_protocol"]
        == evaluation.registration["group_sampling_protocol"],
        "Calibration and final test use different registered sampling protocols",
    )
    for field in ("case_id", "family_id", "parent_id", "independent_group_id"):
        prior = {row[field].casefold() for row in calibration.cohort.values()}
        current = {row[field].casefold() for row in evaluation.cohort.values()}
        require(prior.isdisjoint(current), f"Calibration and final test overlap on {field}")
    prior = {
        sha for row in calibration.cohort.values() for sha in row["sequence_sha256"].split(";")
    }
    current = {
        sha for row in evaluation.cohort.values() for sha in row["sequence_sha256"].split(";")
    }
    require(prior.isdisjoint(current), "Calibration and final test overlap on an exact chain")


def evaluate(snapshot, calibration_plan, calibration_json, final_plan, model):
    prior = registered_batch(snapshot, calibration_plan, model, "calibration")
    report = calibration_report(prior)
    issued = calibration_json.read_bytes()
    require(report == json.loads(issued), "Calibration artifact differs from audited inputs")
    require(report["status"] == "calibrated", "No finite radius for final interval evaluation")
    final = registered_batch(snapshot, final_plan, model, "final_test")
    verify_separation(prior, final)
    issued_sha = sha256(issued).hexdigest()
    require(
        final.registration.get("calibration_sha256") == issued_sha,
        "Final prediction registration must bind the issued calibration",
    )
    require(
        timestamp(final.registration["prediction_registered_at"], "prediction_registered_at")
        > timestamp(
            report["calibration_latest_measurement_at"], "calibration_latest_measurement_at"
        ),
        "Final prediction receipt must follow calibration measurements",
    )

    group_states = {}
    rows = []
    radius = report["radius_pp"]
    quantitative_cases = 0
    for case, design in sorted(final.cohort.items()):
        prediction = final.predictions[case]
        lo, hi = prediction - radius, prediction + radius
        require(math.isfinite(lo) and math.isfinite(hi), "Prediction interval overflowed")
        observed = observed_interval(final.outcomes.get(case))
        state = "indeterminate"
        if observed is not None:
            quantitative_cases += 1
            a, b = observed
            if lo <= a and b <= hi:
                state = "confirmed_covered"
            elif b < lo or hi < a:
                state = "confirmed_miss"
        group = design["independent_group_id"]
        group_states.setdefault(group, set()).add(state)
        rows.append(
            {
                "case_id": case,
                "independent_group_id": group,
                "prediction_pp": prediction,
                "lower_pp": lo,
                "upper_pp": hi,
                "coverage": state,
            }
        )

    totals = Counter()
    for states in group_states.values():
        if "confirmed_miss" in states:
            totals["confirmed_miss"] += 1
        elif states == {"confirmed_covered"}:
            totals["confirmed_covered"] += 1
        else:
            totals["indeterminate"] += 1
    n = len(group_states)
    if len(final.outcomes) < len(final.cohort):
        status = "final_outcomes_pending"
    elif not quantitative_cases:
        status = "final_no_quantitative_outcomes"
    else:
        status = "evaluated"
    return {
        "status": status,
        "method": METHOD,
        "calibration_sha256": issued_sha,
        "final_registration_sha256": final.evidence["registration_file_sha256"],
        "final_results_manifest_sha256": final.evidence.get("results_manifest_sha256"),
        "final_data_sha256": final.evidence["checked_file_sha256"],
        "registered_cases": len(final.cohort),
        "cases_with_outcome_records": len(final.outcomes),
        "cases_with_quantitative_outcomes": quantitative_cases,
        "independent_groups": n,
        "radius_pp": radius,
        "coverage_counts": {
            key: totals[key] for key in ("confirmed_covered", "confirmed_miss", "indeterminate")
        },
        "empirical_group_coverage_bounds": [
            totals["confirmed_covered"] / n,
            1 - totals["confirmed_miss"] / n,
        ]
        if quantitative_cases
        else None,
        "intervals": rows,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    modes = parser.add_subparsers(dest="mode", required=True)
    for command, fields in (
        ("calibrate", ("snapshot", "calibration_plan", "model", "report")),
        (
            "evaluate",
            ("snapshot", "calibration_plan", "calibration_json", "final_plan", "model", "report"),
        ),
    ):
        form = modes.add_parser(command)
        for field in fields:
            form.add_argument(field, type=Path)
    args = parser.parse_args()
    if args.mode == "calibrate":
        result = calibrate(args.snapshot, args.calibration_plan, args.model)
    else:
        result = evaluate(
            args.snapshot, args.calibration_plan, args.calibration_json, args.final_plan, args.model
        )
    args.report.parent.mkdir(parents=True, exist_ok=True)
    with args.report.open("x", encoding="utf-8") as output:
        json.dump(result, output, indent=2, ensure_ascii=False, allow_nan=False)
        output.write("\n")
    print(result["status"])
