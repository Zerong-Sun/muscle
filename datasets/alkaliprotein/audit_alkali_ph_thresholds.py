"""Check threshold crossings on fixed-protocol, held-out alkaline activity curves."""

import argparse
import csv
import json
import math
import re
from collections import Counter, defaultdict
from itertools import pairwise
from pathlib import Path

from alkali_query_inputs import label_interval
from build_dataset import digest
from build_report_views import read_frozen_table
from verify_dataset import read_checked_table, require

TASK = "enzyme_residual_activity_after_alkali"
PANEL_REVIEWS = Path(__file__).with_name("alkali_ph_curve_panels.json")
CURVE_FIELDS = (
    "study_id",
    "source_id",
    "construct_id",
    "readout_id",
    "denominator",
    "exposure_alkali",
    "exposure_alkali_molar",
    "exposure_temperature_c",
    "exposure_duration_h",
    "exposure_cycles",
    "exposure_metadata_json",
    "protocol_steps_json",
)


def known_status(lower, upper, threshold):
    if lower >= threshold:
        return "meets"
    if upper < threshold:
        return "below"
    return "indeterminate"


def compare_status(actual, estimate):
    if estimate == "indeterminate":
        return "indeterminate_prediction"
    return "correct" if actual == estimate else "incorrect"


def bracket_summary(points, threshold):
    """Use consecutive certain observations, exposing any uncertain grid gaps."""
    measured = [known_status(min(p["lower"]), max(p["upper"]), threshold) for p in points]
    predicted = [
        known_status(min(p["prediction"]), max(p["prediction"]), threshold) for p in points
    ]
    comparisons = Counter(
        compare_status(actual, estimate)
        for actual, estimate in zip(measured, predicted, strict=True)
        if actual != "indeterminate"
    )
    measured_indices = [i for i, status in enumerate(measured) if status != "indeterminate"]
    predicted_indices = [i for i, status in enumerate(predicted) if status != "indeterminate"]
    predicted_crossings = [
        (a, b) for a, b in pairwise(predicted_indices) if predicted[a] != predicted[b]
    ]
    brackets = []
    for a, b in pairwise(measured_indices):
        if measured[a] == measured[b]:
            continue
        matched = any(
            a <= x < y <= b and (predicted[x], predicted[y]) == (measured[a], measured[b])
            for x, y in predicted_crossings
        )
        brackets.append(
            {
                "from": measured[a],
                "to": measured[b],
                "ph": [points[a]["ph"], points[b]["ph"]],
                "ambiguous_interior_points": b - a - 1,
                "matched_by_prediction": matched,
            }
        )
    return {
        "measured_grid_status": measured,
        "predicted_grid_status": predicted,
        "point_agreement": dict(comparisons),
        "measured_crossings": brackets,
        "predicted_crossings": [
            {
                "from": predicted[a],
                "to": predicted[b],
                "ph": [points[a]["ph"], points[b]["ph"]],
                "ambiguous_interior_points": b - a - 1,
            }
            for a, b in predicted_crossings
        ],
    }


def load_heldout(views, rounds):
    views_path = views / "views_manifest.json"
    manifest = json.loads(views_path.read_text(encoding="utf-8"))
    report_path = rounds / "report.json"
    report = json.loads(report_path.read_text(encoding="utf-8"))
    require(digest(views_path) == report["frozen_views_sha256"], "Frozen views changed")
    observations = read_checked_table(
        views / "observations.csv", manifest["tables"]["observations.csv"], ("observation_id",)
    )
    selected = {
        row["observation_id"]: row
        for row in observations
        if row["task_id"] == TASK and row["unit"] == "percent" and row["model_eligible"] == "true"
    }
    splits = read_frozen_table(views, "split_manifest.csv", manifest)
    identity_threshold = str(manifest["split_audit"]["primary_threshold_pct"])
    test_groups = {}
    for slot in splits:
        oid = slot["observation_id"]
        if (
            slot["protocol"] == "joint_strict"
            and slot["identity_threshold_pct"] == identity_threshold
            and slot["assignment"] == "test"
            and slot["scorable"] == "true"
            and oid in selected
        ):
            require(oid not in test_groups, f"More than one held-out assignment for {oid}")
            test_groups[oid] = slot["group_id"], slot["fold_id"]
    require(test_groups.keys() == selected.keys(), "Held-out assignments differ from cohort")
    prediction_path = rounds / "heldout_predictions.csv"
    require(digest(prediction_path) == report["prediction_sha256"], "Held-out predictions changed")
    predictions = defaultdict(dict)
    with prediction_path.open(encoding="utf-8", newline="") as stream:
        for result in csv.DictReader(stream):
            oid, model = result["observation_id"], result["model"]
            require(oid in selected and oid not in predictions[model], f"Unexpected {model}/{oid}")
            row = selected[oid]
            require(
                all(row[key] == result[key] for key in ("construct_id", "study_id"))
                and result["group_id"] == test_groups[oid][0]
                and tuple(map(float, (result["lower"], result["upper"]))) == label_interval(row),
                f"Mismatched held-out metadata or labels for {model}/{oid}",
            )
            value = float(result["prediction"])
            require(math.isfinite(value), f"Nonfinite prediction for {model}/{oid}")
            predictions[model][oid] = value
    require(
        predictions.keys() == report["results"].keys()
        and all(rows.keys() == selected.keys() for rows in predictions.values()),
        "Models have different held-out populations",
    )
    return selected, test_groups, predictions, digest(report_path), report["prediction_sha256"]


def collect_curves(observations, tests, panel_reviews):
    reviews = {review["source_id"]: review for review in panel_reviews}
    batches = defaultdict(lambda: defaultdict(list))
    excluded = Counter()
    for oid, row in observations.items():
        if any(
            not row[key]
            for key in (
                "exposure_ph",
                "exposure_temperature_c",
                "exposure_duration_h",
                "readout_id",
                "denominator",
            )
        ):
            excluded["missing_pH_or_fixed_context"] += 1
            continue
        if json.loads(row["protocol_steps_json"]):
            excluded["multi_stage_exposure"] += 1
            continue
        review = reviews.get(row["source_id"])
        batch = row["batch_id"]
        panel = (
            review["panel"] if review and re.fullmatch(review["batch_pattern"], batch) else batch
        )
        key = (*tests[oid], panel, *(row[field] for field in CURVE_FIELDS))
        batches[key][float(row["exposure_ph"])].append(oid)
    curves = []
    for (group, fold, panel, *key), grid in sorted(batches.items()):
        if len(grid) == 1:
            excluded["one_pH_in_matched_protocol"] += sum(map(len, grid.values()))
            continue
        curves.append(
            {
                "group_id": group,
                "fold_id": fold,
                "panel": panel,
                "context": dict(zip(CURVE_FIELDS, key, strict=True)),
                "grid": [
                    {"ph": ph, "observation_ids": sorted(ids)} for ph, ids in sorted(grid.items())
                ],
            }
        )
    return curves, excluded


def audit(views, rounds, thresholds):
    observations, tests, predictions, report_digest, prediction_digest = load_heldout(views, rounds)
    panel_reviews = json.loads(PANEL_REVIEWS.read_text(encoding="utf-8"))
    curves, excluded = collect_curves(observations, tests, panel_reviews)
    evaluated = []
    summary = defaultdict(Counter)
    for curve in curves:
        result = {**curve, "models": {}}
        labels = {}
        for grid_point in curve["grid"]:
            for oid in grid_point["observation_ids"]:
                low, high = label_interval(observations[oid])
                labels[oid] = {
                    "lower": low if math.isfinite(low) else None,
                    "upper": high if math.isfinite(high) else None,
                    "source_locator": observations[oid]["source_locator"],
                    "source_batch_id": observations[oid]["batch_id"],
                }
        result["labels"] = labels
        for model, values in predictions.items():
            points = []
            for entry in curve["grid"]:
                ids = entry["observation_ids"]
                bounds = [label_interval(observations[oid]) for oid in ids]
                low, high = zip(*bounds, strict=True)
                points.append(
                    {
                        "ph": entry["ph"],
                        "lower": low,
                        "upper": high,
                        "prediction": [values[oid] for oid in ids],
                    }
                )
            result["models"][model] = {
                "predictions": {oid: values[oid] for oid in labels},
                "thresholds": {},
            }
            for threshold in thresholds:
                key = f"{threshold:g}"
                comparison = bracket_summary(points, threshold)
                result["models"][model]["thresholds"][key] = comparison
                counts = summary[(model, key)]
                counts.update(comparison["point_agreement"])
                counts["measured_indeterminate_grid_points"] += comparison[
                    "measured_grid_status"
                ].count("indeterminate")
                counts["measured_crossings"] += len(comparison["measured_crossings"])
                counts["predicted_crossings"] += len(comparison["predicted_crossings"])
                counts["matched_crossings"] += sum(
                    crossing["matched_by_prediction"]
                    for crossing in comparison["measured_crossings"]
                )
        evaluated.append(result)
    return {
        "scope": "Retrospective fixed-grid diagnostic of existing held-out predictions",
        "thresholds_percent": thresholds,
        "heldout_report_sha256": report_digest,
        "heldout_predictions_sha256": prediction_digest,
        "panel_reviews_sha256": digest(PANEL_REVIEWS),
        "heldout_observations": len(observations),
        "curve_observations": sum(len(curve["labels"]) for curve in evaluated),
        "curves": len(evaluated),
        "curve_studies": len({curve["context"]["study_id"] for curve in evaluated}),
        "curve_joint_groups": len({curve["group_id"] for curve in evaluated}),
        "excluded_observations": dict(excluded),
        "summary": {
            model: {f"{t:g}": dict(summary[(model, f"{t:g}")]) for t in thresholds}
            for model in predictions
        },
        "details": evaluated,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--views", type=Path, required=True)
    parser.add_argument("--rounds", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--threshold", type=float, nargs="+", default=[50.0, 80.0])
    args = parser.parse_args()
    require(
        len(set(args.threshold)) == len(args.threshold)
        and all(0 <= t <= 100 for t in args.threshold),
        "Thresholds must be distinct percentages between 0 and 100",
    )
    report = audit(args.views, args.rounds, args.threshold)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("x", encoding="utf-8") as stream:
        json.dump(report, stream, ensure_ascii=False, indent=2, allow_nan=False)
        stream.write("\n")


if __name__ == "__main__":
    main()
