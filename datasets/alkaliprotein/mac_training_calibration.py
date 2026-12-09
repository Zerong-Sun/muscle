"""Calibrate and check 90% group prediction intervals for the locked enzyme endpoint."""

import argparse
import json
import math
from collections import Counter, defaultdict
from dataclasses import dataclass
from hashlib import sha256
from itertools import pairwise
from pathlib import Path

from audit_prospective import (
    CASE_FIELDS,
    COHORT_FIELDS,
    INPUT_RECEIPT,
    LOCKED_ENZYME_ENDPOINT,
    PREDICTION_CASE_FIELDS,
    RESULT_FIELDS,
    audit,
    by_case,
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


def registered_outcomes(plan, fingerprints):
    if "results.csv" not in fingerprints:
        return {}
    return by_case(
        read_rows(
            "results.csv",
            checked_bytes(plan / "results.csv", fingerprints["results.csv"]),
            RESULT_FIELDS,
        ),
        "calibration or evaluation outcomes",
    )


def registered_batch(snapshot, plan, model, role):
    evidence = audit(snapshot, plan, model)
    require(
        evidence.get("prediction_input_binding_status") == "verified",
        "Calibration and final evaluation require a verified prediction input receipt",
    )
    # The receipt fixes prediction inputs and outputs. Actual assay conditions,
    # provenance and sample identity still depend on source review.
    record = json.loads(
        checked_bytes(plan / "registration.json", evidence["registration_file_sha256"])
    )
    require(record.get("validation_role") == role, f"Expected a pre-registered {role} cohort")
    for field in ("group_sampling_protocol", "independent_group_review_reference"):
        value = record.get(field)
        require(isinstance(value, str) and value.strip(), f"Missing {field}")
    lock = evidence["model_lock_manifest_sha256"]
    checked_bytes(model.with_name("lock_manifest.json"), lock)
    artifact = json.loads(checked_bytes(model, evidence["declared_model_sha256"]))
    require((artifact["task_id"], artifact["unit"]) == ENDPOINT, "Unexpected calibration endpoint")
    fingerprints = evidence["checked_file_sha256"]
    checked_bytes(plan / INPUT_RECEIPT, fingerprints[INPUT_RECEIPT])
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
    outcomes = registered_outcomes(plan, fingerprints)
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
        "prediction_input_binding_status": batch.evidence["prediction_input_binding_status"],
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
        "prediction_input_binding_status": final.evidence["prediction_input_binding_status"],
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


def registered_profile_groups(plan, registration, hashes):
    """Load every preregistered group as one complete, fixed-assay pH curve."""
    grid = registration.get("ph_profile_grid")
    require(
        isinstance(grid, list)
        and len(grid) >= 2
        and all(type(ph) in (int, float) and math.isfinite(ph) for ph in grid)
        and len(set(grid)) == len(grid),
        "Register a pH profile grid with at least two distinct finite numbers",
    )
    grid = sorted(grid)
    cohorts = by_case(
        read_rows(
            "cohort.csv",
            checked_bytes(plan / "cohort.csv", hashes["cohort.csv"]),
            (*COHORT_FIELDS, "independent_group_id"),
            blinded=True,
        ),
        "pH profile cohorts",
    )
    cases = by_case(
        read_rows(
            "cases.csv",
            checked_bytes(plan / "cases.csv", hashes["cases.csv"]),
            PREDICTION_CASE_FIELDS,
            blinded=True,
        ),
        "pH profile cases",
    )
    profiles = defaultdict(list)
    common_assay = None
    for key, case in cases.items():
        exposure = {}
        for name in ("temperature_c", "duration_h", "alkali_molar", "cycles"):
            value = case[f"exposure_{name}"]
            if value.strip():
                exposure[name] = float(value)
                require(
                    math.isfinite(exposure[name])
                    and (name == "temperature_c" or exposure[name] >= 0),
                    f"{key}: invalid exposure {name}",
                )
        exposure["alkali"] = case["exposure_alkali"]
        metadata = json.loads(case["exposure_metadata_json"] or "{}")
        protocol = json.loads(case["readout_protocol_json"] or "{}")
        require(isinstance(metadata, dict), f"{key}: exposure metadata must be an object")
        require(
            all(
                json.loads(case.get(field) or "[]") == []
                for field in ("protocol_steps_json", "protocol_steps")
            )
            and not metadata.get("protocol_steps"),
            f"{key}: a pH profile requires a single-stage exposure",
        )
        require(
            not {"ph", "exposure_ph"}.intersection(metadata),
            f"{key}: declare treatment pH only in exposure_ph",
        )
        buffer = metadata.get("buffer")
        require(
            {"temperature_c", "duration_h"} <= exposure.keys()
            and (
                (isinstance(buffer, str) and bool(buffer.strip()))
                or (bool(exposure["alkali"].strip()) and exposure.get("alkali_molar", 0) > 0)
            ),
            f"{key}: record fixed temperature, duration and a buffer or quantified reagent",
        )
        require(
            isinstance(protocol, dict) and protocol and case["denominator"].strip(),
            f"{key}: a pH profile requires the registered assay protocol and reference",
        )
        assay = {
            "fixed_exposure": exposure,
            "fixed_exposure_metadata": metadata,
            "readout_protocol": protocol,
            "denominator": case["denominator"],
        }
        # Compare complete JSON objects, without stripping buffer or readout details.
        if common_assay is None:
            common_assay = assay
        require(
            json.dumps(assay, sort_keys=True, allow_nan=False)
            == json.dumps(common_assay, sort_keys=True, allow_nan=False),
            f"{key}: a pH profile requires one fixed exposure and readout protocol",
        )
        ph = float(case["exposure_ph"])
        require(math.isfinite(ph), f"{key}: treatment pH must be finite")
        group = cohorts[key]["independent_group_id"].strip().casefold()
        profiles[group].append(
            {
                "case_id": key,
                "condition_id": case["condition_id"],
                "ph": ph,
                "construct_id": case["construct_id"],
            }
        )
    for group, points in profiles.items():
        points.sort(key=lambda point: point["ph"])
        require(
            [point["ph"] for point in points] == grid
            and len({point["construct_id"] for point in points}) == 1
            and len({point["condition_id"] for point in points}) == len(grid),
            f"{group}: expected one construct and one case per registered pH grid value",
        )
    return grid, common_assay, profiles


def grid_transition(left, right):
    if "indeterminate" in (left, right):
        return None
    if left == right:
        return f"same_{left}"
    return "down" if left == "meets" else "up"


def compare_transitions(measured, predicted):
    crossings = {"up", "down"}
    if measured is None:
        return "unadjudicated"
    if predicted is None:
        return "withheld_at_crossing" if measured in crossings else "withheld_without_crossing"
    if measured == predicted:
        return "matched_crossing" if measured in crossings else "matched_stable_side"
    if measured in crossings and predicted in crossings:
        return "reversed_crossing"
    if measured in crossings:
        return "missed_crossing"
    if predicted in crossings:
        return "false_crossing"
    return "opposite_stable_side"


def validate_threshold(points, predicted_states, outcomes, threshold):
    """Compare audited outcomes with issued classifications on every registered edge."""
    from audit_alkali_ph_thresholds import known_status

    grid = []
    for point, predicted in zip(points, predicted_states, strict=True):
        case_id = point["case_id"]
        outcome = outcomes.get(case_id)
        interval = observed_interval(outcome)
        measured = known_status(*interval, threshold) if interval is not None else "indeterminate"
        if measured == "indeterminate":
            agreement = "unadjudicated"
        elif predicted == "indeterminate":
            agreement = "withheld"
        else:
            agreement = "matched" if measured == predicted else "wrong_side"
        grid.append(
            {
                "case_id": case_id,
                "ph": point["ph"],
                "outcome_status": outcome["outcome_status"]
                if outcome is not None
                else "not_recorded",
                "label_kind": (outcome["label_kind"] or None) if outcome is not None else None,
                "observed_bounds_pp": [
                    value if math.isfinite(value) else None for value in interval
                ]
                if interval is not None
                else None,
                "source_ref": outcome["source_ref"] if outcome is not None else None,
                "measured_threshold_status": measured,
                "predicted_threshold_status": predicted,
                "agreement": agreement,
            }
        )

    transitions = []
    for left, right in pairwise(grid):
        measured = grid_transition(
            left["measured_threshold_status"], right["measured_threshold_status"]
        )
        predicted = grid_transition(
            left["predicted_threshold_status"], right["predicted_threshold_status"]
        )
        transitions.append(
            {
                "ph": [left["ph"], right["ph"]],
                "measured_transition": measured,
                "predicted_transition": predicted,
                "agreement": compare_transitions(measured, predicted),
            }
        )
    states = {point["agreement"] for point in grid}
    return {
        "grid": grid,
        "adjacent_transitions": transitions,
        "all_measured_grid_points_decidable": "unadjudicated" not in states,
        "exact_grid_agreement": None if "unadjudicated" in states else states == {"matched"},
    }


def registered_ph_profiles(
    snapshot, calibration_plan, calibration_json, final_plan, model, threshold
):
    """Expose simultaneous intervals only for a matching preregistered pH profile design."""
    from ph_tolerance_profile import threshold_summary

    require(
        threshold is None or (type(threshold) in (int, float) and 0 <= threshold <= 100),
        "Activity threshold must be a percentage from 0 to 100",
    )
    evaluated = evaluate(snapshot, calibration_plan, calibration_json, final_plan, model)
    issued = json.loads(checked_bytes(calibration_json, evaluated["calibration_sha256"]))
    cal_registration = json.loads(
        checked_bytes(calibration_plan / "registration.json", issued["registration_sha256"])
    )
    final_registration = json.loads(
        checked_bytes(final_plan / "registration.json", evaluated["final_registration_sha256"])
    )
    cal_grid, cal_assay, _ = registered_profile_groups(
        calibration_plan, cal_registration, issued["input_sha256"]
    )
    final_grid, assay, curves = registered_profile_groups(
        final_plan, final_registration, evaluated["final_data_sha256"]
    )
    require(cal_grid == final_grid, "Calibration and final pH profiles must use the same grid")
    require(
        json.dumps(cal_assay, sort_keys=True, allow_nan=False)
        == json.dumps(assay, sort_keys=True, allow_nan=False),
        "Calibration and final pH profiles must use the same exposure and assay",
    )
    model_id = json.loads(checked_bytes(model, issued["frozen_model_sha256"]))["model"]
    intervals = {row["case_id"]: row for row in evaluated["intervals"]}
    outcomes = (
        registered_outcomes(final_plan, evaluated["final_data_sha256"])
        if threshold is not None
        else {}
    )
    fingerprints = {
        "calibration_sha256": evaluated["calibration_sha256"],
        "final_registration_sha256": evaluated["final_registration_sha256"],
        "frozen_model_sha256": issued["frozen_model_sha256"],
    }
    profiles = []
    for group, curve in sorted(curves.items()):
        points = []
        for case in curve:
            interval = intervals[case["case_id"]]
            require(
                interval["independent_group_id"] == group,
                "Interval group differs from the pH curve",
            )
            points.append(
                {
                    **case,
                    "coverage": interval["coverage"],
                    "endpoint": {
                        "prediction": interval["prediction_pp"],
                        "task_id": ENDPOINT[0],
                        "unit": ENDPOINT[1],
                        "model_id": model_id,
                        "support_status": "supported",
                        "support": {"design": "registered_fixed_exposure_ph_grid"},
                        "calibration_status": "calibrated",
                        "uncertainty": {
                            "lower": interval["lower_pp"],
                            "upper": interval["upper_pp"],
                            "level": issued["target_coverage"],
                            "scope": "simultaneous_ph_grid",
                            "grid_ph": final_grid,
                            "independent_group_id": group,
                            **fingerprints,
                        },
                    },
                }
            )
        profile = {
            "independent_group_id": group,
            "construct_id": curve[0]["construct_id"],
            "points": points,
            "threshold": threshold_summary(points, threshold),
        }
        if threshold is not None:
            profile["threshold_validation"] = validate_threshold(
                points,
                profile["threshold"]["grid_status"],
                outcomes,
                threshold,
            )
        profiles.append(profile)
    threshold_metrics = {}
    if threshold is not None:
        registered_thresholds = final_registration.get("ph_profile_thresholds_percent", [])
        require(
            isinstance(registered_thresholds, list)
            and all(
                type(value) in (int, float) and 0 <= value <= 100 for value in registered_thresholds
            ),
            "Registered pH profile activity thresholds must be percentage numbers from 0 to 100",
        )
        validations = [profile["threshold_validation"] for profile in profiles]
        point_counts = Counter(point["agreement"] for v in validations for point in v["grid"])
        edge_counts = Counter(
            edge["agreement"] for v in validations for edge in v["adjacent_transitions"]
        )
        threshold_metrics = {
            "activity_threshold_percent": threshold,
            "threshold_registration_status": "pre_registered"
            if threshold in registered_thresholds
            else "exploratory",
            "independent_groups": len(validations),
            "groups_with_all_measured_grid_points_decidable": sum(
                v["all_measured_grid_points_decidable"] for v in validations
            ),
            "groups_with_exact_grid_agreement": sum(
                v["exact_grid_agreement"] is True for v in validations
            ),
            "point_counts": dict(sorted(point_counts.items())),
            "adjacent_transition_counts": dict(sorted(edge_counts.items())),
        }
    return {
        "schema_version": 1,
        "status": "registered_ph_profiles",
        "coverage_status": evaluated["status"],
        "empirical_group_coverage_bounds": evaluated["empirical_group_coverage_bounds"],
        "coverage_scope": (
            "Simultaneous within a sampled group if the registered groups are exchangeable."
        ),
        "calibration_independent_groups": issued["independent_groups"],
        "radius_pp": issued["radius_pp"],
        "assay": assay,
        "final_results_manifest_sha256": evaluated["final_results_manifest_sha256"],
        **fingerprints,
        "profiles": profiles,
        **({"threshold_validation_summary": threshold_metrics} if threshold is not None else {}),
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
        (
            "profile",
            ("snapshot", "calibration_plan", "calibration_json", "final_plan", "model", "report"),
        ),
    ):
        form = modes.add_parser(command)
        for field in fields:
            form.add_argument(field, type=Path)
        if command == "profile":
            form.add_argument("--threshold", type=float)
    args = parser.parse_args()
    if args.mode == "calibrate":
        result = calibrate(args.snapshot, args.calibration_plan, args.model)
    elif args.mode == "evaluate":
        result = evaluate(
            args.snapshot, args.calibration_plan, args.calibration_json, args.final_plan, args.model
        )
    else:
        result = registered_ph_profiles(
            args.snapshot,
            args.calibration_plan,
            args.calibration_json,
            args.final_plan,
            args.model,
            args.threshold,
        )
    args.report.parent.mkdir(parents=True, exist_ok=True)
    with args.report.open("x", encoding="utf-8") as output:
        json.dump(result, output, indent=2, ensure_ascii=False, allow_nan=False)
        output.write("\n")
    print(result["status"])
