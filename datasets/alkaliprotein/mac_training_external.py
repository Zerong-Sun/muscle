"""Attach condition/sequence support to frozen predictions and score received blind outcomes."""

from __future__ import annotations

import argparse
import csv
import json
import math
from collections import Counter, defaultdict
from pathlib import Path
from statistics import fmean

from alkali_query_inputs import optional_bound
from audit_alkali_ph_thresholds import PANEL_REVIEWS, collect_curves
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


def same_temperature_and_duration(case, training):
    fields = ("exposure_temperature_c", "exposure_duration_h")
    has_conditions = all(case.get(field) not in (None, "") for field in fields)
    return has_conditions, [
        row
        for row in training
        if has_conditions
        and row["exposure_ph"] not in (None, "")
        and all(
            row[field] not in (None, "") and float(row[field]) == float(case[field])
            for field in fields
        )
    ]


def matched_ph_support(case, training):
    """Describe the observed pH grid at the query's exact temperature and duration."""
    has_conditions, matches = same_temperature_and_duration(case, training)
    grid = sorted({float(row["exposure_ph"]) for row in matches})
    phase = "case_value_missing"
    if has_conditions and case.get("exposure_ph") not in (None, ""):
        ph = float(case["exposure_ph"])
        if not grid:
            phase = "no_matched_temperature_and_duration"
        elif ph in grid:
            phase = "observed_ph"
        elif grid[0] < ph < grid[-1]:
            phase = "between_observed_ph_values"
        else:
            phase = "outside_observed_ph_span"
    readout = json.loads(case.get("readout_protocol_json") or "{}")
    return {
        "ph_status": phase,
        "observed_ph": grid,
        "training_observations": len(matches),
        "training_studies": len({row["study_id"] for row in matches}),
        "exact_readout_training_observations": sum(
            bool(readout) and json.loads(row["readout_protocol_json"] or "{}") == readout
            for row in matches
        ),
    }


def native_buffer_overlay(path, training):
    with path.open(encoding="utf-8", newline="") as stream:
        entries = list(csv.DictReader(stream, delimiter="\t"))
    original = {row["observation_id"]: row for row in training}
    joined = {row["observation_id"]: row for row in entries}
    require(
        len(joined) == len(entries) and joined.keys() == original.keys(),
        "Buffer overlay cohort mismatch",
    )
    for key, entry in joined.items():
        row = original[key]
        require(
            entry["exposure_id"] == row["exposure_id"]
            and entry["study_id"] == row["study_id"]
            and float(entry["exposure_ph"]) == float(row["exposure_ph"]),
            f"Buffer overlay exposure mismatch for {key}",
        )
        require(
            entry["concentration_basis"]
            in {"reported_incubation_buffer", "buffer_stock_before_mixing"}
            and entry["reviewed_buffer_name"].strip()
            and (
                entry["concentration_basis"] == "reported_incubation_buffer"
                or not entry["reviewed_exposure_buffer_molar"]
            ),
            f"Invalid buffer overlay evidence for {key}",
        )
    return joined


def buffer_name(value):
    require(value is None or isinstance(value, str), "Exposure buffer must be a name")
    if not value:
        return None
    text = " ".join(value.casefold().replace("–", "-").split())
    reviewed_aliases = {"britton-robinson universal buffer": "britton-robinson"}
    return reviewed_aliases.get(text, text)


def buffer_molarity(*values):
    require(not any(isinstance(value, bool) for value in values), "Buffer molarity must be numeric")
    concentrations = {float(value) for value in values if value not in (None, "")}
    require(
        len(concentrations) <= 1
        and all(math.isfinite(value) and value > 0 for value in concentrations),
        "Exposure buffer molarity must be a single positive concentration",
    )
    return next(iter(concentrations), None)


def supported_grid(rows, ph):
    return {
        "observed_ph": sorted({float(row["exposure_ph"]) for row in rows}),
        "training_observations": len(rows),
        "training_studies": len({row["study_id"] for row in rows}),
        "observations_at_query_ph": sum(float(row["exposure_ph"]) == ph for row in rows),
    }


def bracketing_panels(rows, ph):
    if ph is None or not rows:
        return []
    selected = {row["observation_id"]: row for row in rows}
    reviews = json.loads(PANEL_REVIEWS.read_text(encoding="utf-8"))
    curves, _ = collect_curves(selected, dict.fromkeys(selected, ("", "")), reviews)
    return [
        {
            "source_panel": curve["panel"],
            "study_id": curve["context"]["study_id"],
            "construct_id": curve["context"]["construct_id"],
            "readout_id": curve["context"]["readout_id"],
            "observed_ph": [point["ph"] for point in curve["grid"]],
        }
        for curve in curves
        if curve["grid"][0]["ph"] < ph < curve["grid"][-1]["ph"]
    ]


def reported_formulation(row, overlay):
    if overlay is not None:
        entry = overlay[row["observation_id"]]
        return entry["reviewed_buffer_name"], buffer_molarity(
            entry["reviewed_exposure_buffer_molar"]
        )
    details = json.loads(row.get("exposure_metadata_json") or "{}")
    return details.get("buffer"), buffer_molarity(
        details.get("buffer_molar"), details.get("buffer_concentration_molar")
    )


def formulation_support(case, training, overlay=None):
    details = json.loads(case.get("exposure_metadata_json") or "{}")
    query_name = buffer_name(details.get("buffer"))
    query_molarity = buffer_molarity(
        details.get("buffer_molar"), details.get("buffer_concentration_molar")
    )
    ph = float(case["exposure_ph"]) if case.get("exposure_ph") not in (None, "") else None
    readout = json.loads(case.get("readout_protocol_json") or "{}")
    _, matches = same_temperature_and_duration(case, training)
    name_matches = []
    same_concentration = []
    assay_compatible = []
    reported_names = Counter()
    known_concentrations = 0
    for row in matches:
        name, molarity = reported_formulation(row, overlay)
        if name:
            reported_names[name] += 1
        if name and molarity is not None:
            known_concentrations += 1
        if not query_name or buffer_name(name) != query_name:
            continue
        name_matches.append(row)
        if query_molarity is None or molarity != query_molarity:
            continue
        same_concentration.append(row)
        if (
            readout
            and readout == json.loads(row["readout_protocol_json"] or "{}")
            and case["denominator"] == row["denominator"]
        ):
            assay_compatible.append(row)
    return {
        "query_buffer_name": query_name,
        "query_reported_exposure_buffer_molar": query_molarity,
        "query_buffer_status": (
            "name_not_reported"
            if not query_name
            else "concentration_not_reported"
            if query_molarity is None
            else "name_and_concentration_reported"
        ),
        "formulation_metadata_basis": "reviewed_overlay" if overlay is not None else "frozen_views",
        "buffer_names_at_same_temperature_and_duration": dict(sorted(reported_names.items())),
        "training_rows_with_buffer_name": sum(reported_names.values()),
        "training_rows_with_buffer_name_and_concentration": known_concentrations,
        "same_buffer_name": supported_grid(name_matches, ph),
        "same_buffer_name_and_concentration": supported_grid(same_concentration, ph),
        "also_same_readout_and_denominator": supported_grid(assay_compatible, ph),
        "recorded_panel_brackets": bracketing_panels(assay_compatible, ph),
    }


def external_support(artifact, views, cases, chains, buffer_overlay=None):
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
    overlay = (
        native_buffer_overlay(buffer_overlay, training) if buffer_overlay is not None else None
    )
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
                "training_at_same_temperature_and_duration": matched_ph_support(row, training),
                **(
                    {"reviewed_formulation_support": formulation_support(row, training, overlay)}
                    if overlay is not None
                    else {}
                ),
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
        **({"buffer_overlay_sha256": digest(buffer_overlay)} if overlay is not None else {}),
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
            lo = optional_bound(row["lower"], -math.inf)
            hi = optional_bound(row["upper"], math.inf)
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
    support.add_argument("--buffer-overlay", type=Path)
    score = sub.add_parser("score")
    for name in ("snapshot", "plan_dir", "model", "output"):
        score.add_argument(name, type=Path)
    args = parser.parse_args()
    result = (
        external_support(args.artifact, args.views, args.cases, args.chains, args.buffer_overlay)
        if args.action == "support"
        else score_outcomes(args.snapshot, args.plan_dir, args.model)
    )
    require(not args.output.exists(), "Choose a new report path")
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("x", encoding="utf-8") as output:
        json.dump(result, output, indent=2, allow_nan=False)
        output.write("\n")
