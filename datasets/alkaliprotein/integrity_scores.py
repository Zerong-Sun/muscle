"""Build auditable endpoint scorecards for a single construct under one exposure."""

import argparse
import json
import math
from hashlib import sha256
from pathlib import Path

SCORE_SCHEMA_VERSION = 1
AXES = (
    "physical_shape",
    "physical_chain",
    "physical_assembly",
    "chemical_global_or_site",
    "function_binding_or_activity",
)
PHYSICAL_AXES = AXES[:3]
CHEMICAL_AXIS = AXES[3]
SUPPORTED = {"supported", "limited"}
SUPPORT_STATES = SUPPORTED | {"out_of_domain", "unavailable", "unknown"}
MEASUREMENT_KINDS = {"raw", "retained_fraction", "success_probability"}
COMPARISON_FIELDS = ("axis", "endpoint_id", "unit", "reference", "scope")


def nonempty_text(value, field):
    if not isinstance(value, str) or not value.strip():
        raise ValueError(f"{field} must be a nonempty string")
    return value


def finite_number(value, field):
    if not isinstance(value, bool) and isinstance(value, (int, float)):
        try:
            if math.isfinite(value):
                return value
        except OverflowError as exc:
            raise ValueError(f"{field} must be a finite number") from exc
    raise ValueError(f"{field} must be a finite number")


def comparison_key(entry):
    return tuple(entry[name] for name in COMPARISON_FIELDS)


def parse_uncertainty(value):
    if value is None:
        return None
    if not isinstance(value, dict):
        raise ValueError("uncertainty must be an object or null")
    lower = value.get("lower")
    upper = value.get("upper")
    if lower is not None:
        finite_number(lower, "uncertainty.lower")
    if upper is not None:
        finite_number(upper, "uncertainty.upper")
    if lower is not None and upper is not None and lower > upper:
        raise ValueError("Uncertainty bounds are inverted")
    if "level" in value and not 0 < finite_number(value["level"], "uncertainty.level") < 1:
        raise ValueError("uncertainty.level must be inside (0, 1)")
    return value


def reviewed_comparison(entry):
    axis = nonempty_text(entry.get("axis"), "axis")
    if axis not in AXES:
        raise ValueError(f"Unknown score axis {axis!r}")
    scope = entry.get("scope", "endpoint" if axis != CHEMICAL_AXIS else None)
    if scope not in ({"global", "site"} if axis == CHEMICAL_AXIS else {"endpoint"}):
        raise ValueError(f"Invalid scope {scope!r} for {axis}")
    return {
        "axis": axis,
        "endpoint_id": nonempty_text(entry.get("endpoint_id"), "endpoint_id"),
        "unit": nonempty_text(entry.get("unit"), "unit"),
        "reference": nonempty_text(entry.get("reference"), "reference"),
        "scope": scope,
    }


def parse_endpoint(entry):
    row = reviewed_comparison(entry)
    if row["scope"] == "site":
        row["site_id"] = nonempty_text(entry.get("site_id"), "site_id")
    value = entry.get("prediction")
    if value is not None:
        finite_number(value, "prediction")
    support = entry.get("support_status", "unknown")
    if support not in SUPPORT_STATES:
        raise ValueError(f"Unknown support status {support!r}")
    kind = entry.get("measurement_kind", "raw")
    if kind not in MEASUREMENT_KINDS:
        raise ValueError(f"Unknown measurement kind {kind!r}")
    row.update(
        prediction=value,
        evidence_tier=nonempty_text(entry.get("evidence_tier", "unassigned"), "evidence_tier"),
        support_status=support,
        calibration_status=nonempty_text(
            entry.get("calibration_status", "not_assessed"), "calibration_status"
        ),
        measurement_kind=kind,
        uncertainty=parse_uncertainty(entry.get("uncertainty")),
    )
    for field in ("condition_id", "model_id", "support", "provenance", "site"):
        if field in entry:
            row[field] = entry[field]
    return row


def weights_for(weights, members):
    if not isinstance(weights, dict) or set(weights) != set(members):
        raise ValueError("Application weights must specify each required component")
    for member in members:
        if finite_number(weights[member], f"weight for {member}") <= 0:
            raise ValueError("Application weights must be positive")
    if not math.isclose(sum(weights.values()), 1, rel_tol=0, abs_tol=1e-9):
        raise ValueError("Application weights must sum to one")
    return weights


def parse_policy(policy):
    if policy is None:
        return None, {}, None
    if not isinstance(policy, dict):
        raise ValueError("Score policy must be an object")
    if type(policy.get("schema_version")) is not int or policy["schema_version"] != 1:
        raise ValueError("Expected a version 1 score policy")
    name = nonempty_text(policy.get("policy_id"), "policy_id")
    thresholds = {}
    for rule in policy.get("thresholds", []):
        key = comparison_key(reviewed_comparison(rule))
        low = finite_number(rule.get("unfavorable"), "unfavorable")
        high = finite_number(rule.get("favorable"), "favorable")
        if low == high or key in thresholds:
            raise ValueError("Each endpoint needs distinct anchors and one threshold rule")
        rationale = nonempty_text(rule.get("basis"), "threshold basis")
        thresholds[key] = (low, high, rationale)
    aggregation = policy.get("aggregation")
    if aggregation is not None:
        aggregation = {
            "comparability_basis": nonempty_text(
                aggregation.get("comparability_basis"), "comparability_basis"
            ),
            "physical_weights": weights_for(aggregation.get("physical_weights"), PHYSICAL_AXES),
            "integrity_weights": weights_for(
                aggregation.get("integrity_weights"), ("physical", "chemical")
            ),
        }
    return name, thresholds, aggregation


def scored_endpoint(row, thresholds):
    value = row["prediction"]
    if value is None:
        return None, "prediction_missing"
    if row["support_status"] not in SUPPORTED:
        return None, "unsupported_prediction"
    rule = thresholds.get(comparison_key(row))
    if rule is not None:
        low, high, rationale = rule
        score = min(1, max(0, (value - low) / (high - low))) * 100
        return {
            "value": score,
            "kind": "application_threshold",
            "basis": rationale,
            "unfavorable": low,
            "favorable": high,
        }, "scored"
    kind = row["measurement_kind"]
    if kind == "raw":
        return None, "no_score_mapping"
    if kind == "success_probability" and row["calibration_status"] != "calibrated":
        return None, "probability_uncalibrated"
    units = {"fraction": 1, "percent": 100}
    if kind == "success_probability":
        units["probability"] = 1
    upper = units.get(row["unit"])
    if upper is None:
        return None, "incompatible_score_unit"
    if not 0 <= value <= upper:
        return None, "prediction_outside_score_range"
    return {"value": value / upper * 100, "kind": kind}, "scored"


def unique_component(rows):
    candidates = [
        row
        for row in rows
        if row["score"] is not None
        and row["support_status"] == "supported"
        and row["scope"] != "site"
        and row.get("site") is None
    ]
    return candidates[0] if len(candidates) == 1 else None


def aggregation_issue(components):
    if any(row is None for row in components.values()):
        return "missing_or_ambiguous_components"
    values = list(components.values())
    condition = values[0].get("condition_id")
    if (
        not isinstance(condition, str)
        or not condition
        or any(row.get("condition_id") != condition for row in values)
    ):
        return "incomparable_conditions"
    if len({row["score"]["kind"] for row in values}) != 1:
        return "mixed_score_semantics"
    return None


def component_details(row):
    return {
        "endpoint_id": row["endpoint_id"],
        "value": row["score"]["value"],
        "unit": row["unit"],
        "reference": row["reference"],
    }


def aggregate_scores(axes, aggregation):
    output = {"status": "no_aggregation_policy", "physical": None, "integrity": None}
    if aggregation is None:
        return output
    components = {axis: unique_component(axes[axis]) for axis in PHYSICAL_AXES}
    physical_issue = aggregation_issue(components)
    if physical_issue:
        return {**output, "status": physical_issue}
    physical = sum(
        components[axis]["score"]["value"] * weight
        for axis, weight in aggregation["physical_weights"].items()
    )
    details = {axis: component_details(row) for axis, row in components.items()}
    output.update(physical=physical, policy=aggregation, inputs=details)
    chemical = unique_component(axes[CHEMICAL_AXIS])
    combined_issue = aggregation_issue({**components, CHEMICAL_AXIS: chemical})
    if combined_issue:
        return {**output, "status": combined_issue}
    weights = aggregation["integrity_weights"]
    details[CHEMICAL_AXIS] = component_details(chemical)
    return {
        **output,
        "status": "application_index",
        "integrity": physical * weights["physical"]
        + chemical["score"]["value"] * weights["chemical"],
    }


def build_scorecard(rows, policy=None):
    """Return separate P/C/F endpoint outputs with optional decision-policy scores."""
    name, thresholds, aggregation = parse_policy(policy)
    axes = {axis: [] for axis in AXES}
    for entry in rows:
        row = parse_endpoint(entry)
        row["score"], row["score_status"] = scored_endpoint(row, thresholds)
        axes[row["axis"]].append(row)
    supported = {
        axis: [
            row
            for row in entries
            if row["prediction"] is not None and row["support_status"] in SUPPORTED
        ]
        for axis, entries in axes.items()
    }
    if all(supported.values()) and any(
        row["scope"] == "global" for row in supported[CHEMICAL_AXIS]
    ):
        coverage_status = "all_axes_available"
    elif any(supported.values()):
        coverage_status = "partial"
    else:
        coverage_status = "unavailable"
    return {
        "schema_version": SCORE_SCHEMA_VERSION,
        "policy_id": name,
        "policy_sha256": (
            sha256(json.dumps(policy, sort_keys=True, allow_nan=False).encode()).hexdigest()
            if policy is not None
            else None
        ),
        "coverage_status": coverage_status,
        "coverage": {
            axis: {
                "supported_predictions": len(entries),
                "scores": sum(row["score"] is not None for row in entries),
            }
            for axis, entries in supported.items()
        },
        **axes,
        "application_indices": aggregate_scores(axes, aggregation),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "predictions", type=Path, help="JSON array of endpoint predictions for a case"
    )
    parser.add_argument("output", type=Path)
    parser.add_argument("--policy", type=Path, help="Version 1 application policy in JSON")
    args = parser.parse_args()
    contents = args.predictions.read_bytes()
    rows = json.loads(contents)
    if not isinstance(rows, list):
        parser.error("predictions must be a JSON array")
    policy = json.loads(args.policy.read_text(encoding="utf-8")) if args.policy else None
    scorecard = build_scorecard(rows, policy)
    scorecard["prediction_input_sha256"] = sha256(contents).hexdigest()
    result = json.dumps(scorecard, indent=2, allow_nan=False)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(result + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
