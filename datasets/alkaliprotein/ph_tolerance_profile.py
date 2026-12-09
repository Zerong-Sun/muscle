"""Sweep pretreatment pH at fixed exposure and assay conditions using frozen endpoints.

A case uses the native predictor's endpoint and control fields plus a non-empty
ph_values array. An optional sequence string is a single unknown-copy chain.
Reported activity is an endpoint value in percent of that assay's control.
Threshold assessment uses simultaneous prediction intervals on the requested grid.
The measured-only mode compares individually identified assays in a registered source panel.
The physchem-only mode calculates descriptors and scoped kinetics without loading models.
"""

import argparse
import csv
import json
import math
import re
from collections import defaultdict
from hashlib import sha256
from itertools import pairwise
from pathlib import Path

from alkali_physchem import resolve_structure_paths
from alkali_query_inputs import (
    DEFAULT_BUFFER_OVERLAY,
    MODELS,
    TASK_FIELDS,
    WORK,
    finite_number,
    parse_exposure,
    text_field,
)
from alkali_risk_score import (
    DEFAULT_WEIGHTS,
    UNCONFIRMED_TERMINI,
    UNRESOLVED_SITE_LOCALIZATION,
    build_risk_report,
    chain_copies_match,
    chain_copy_numbers,
    chain_termini,
    composition_checks,
    condition_values,
    equal_condition_value,
    evidence_conditions_and_termini,
    evidence_lookup,
    evidence_references,
    measurement_context_issue,
    read_conditions,
    recovery_context,
    reference_chain_mapping,
    sequence_chains,
    signed_index,
    terminal_match_status,
)
from build_dataset import EXPOSURE_FIELDS, digest
from endpoint_registry import RESIDUAL
from integrity_scores import AXES, nonempty_text, parse_uncertainty, weights_for
from reference_evidence_catalog import (
    SEQUENCE_STATUS,
    load_reference_catalog,
    output_overlaps_inputs,
)
from verify_dataset import require

EXPOSURE_NUMBERS = {
    "temperature_c": "temperature_c",
    "duration_h": "duration_h",
    "alkali_molar": "naoh_m",
    "cycles": "cycles",
}
PH_MENTION = re.compile(r"(?i)\bpH\s*(?:=\s*)?-?\d+(?:\.\d+)?\b")
SHA256 = re.compile(r"[0-9a-f]{64}")
MEASURED_ENDPOINT_FIELDS = ("axis", "endpoint_id", "unit", "reference", "measurement_kind")


def query_chains(case, recorded_chains):
    from predict_integrity_endpoints import chain_sequences, input_chains

    require("sequence" not in case or "chains" not in case, "Use sequence or chains")
    if "sequence" in case:
        shorthand = sequence_chains({"sequence": case["sequence"]})["A"]
        case = {**case, "chains": [{"sequence": shorthand, "role": "query"}]}
    native = input_chains(case)
    if not native:
        native = recorded_chains.get(case.get("construct_id"), [])
    require(native, "Provide an assayed construct ID or its complete chain sequences")
    return case, chain_sequences(native)


def ph_grid(case):
    grid = case.get("ph_values")
    require(isinstance(grid, list) and grid, "ph_values must be a nonempty list")
    values = [finite_number(value, "ph_values") for value in grid]
    require(len(set(values)) == len(values), "ph_values must be unique")
    return sorted(values)


def sweep_template(case, cohort):
    from predict_integrity_endpoints import resolve_context

    scalars, details, protocol, exposure_id, readout_id, exact, reasons = resolve_context(
        case, cohort
    )
    require(not case.get("exposure_id") or exact, ". ".join(reasons))
    recorded = next((row for row in cohort if row["exposure_id"] == exposure_id), {})
    steps = case.get("protocol_steps") or json.loads(recorded.get("protocol_steps_json", "[]"))
    require(not steps, "A pH sweep requires one exposure stage outside a multi-step protocol")
    raw_exposure = {
        key.removeprefix("exposure_"): value
        for key, value in scalars.items()
        if value not in (None, "")
    }
    fixed = {
        name: finite_number(raw_exposure[name], name)
        for name in EXPOSURE_NUMBERS
        if name in raw_exposure
    }
    require(
        {"temperature_c", "duration_h"} <= fixed.keys(),
        "The pH sweep requires fixed temperature_c and duration_h",
    )
    require(
        all(fixed[key] >= 0 for key in fixed if key != "temperature_c"),
        "Duration, molarity and cycles must be nonnegative",
    )
    original_ph = raw_exposure.get("ph")
    original_ph = finite_number(original_ph, "exposure.ph") if original_ph is not None else None
    template = {
        key: value
        for key, value in case.items()
        if key
        not in (
            "exposure",
            "exposure_id",
            "exposure_metadata",
            "ph_values",
            "activity_threshold_percent",
            "sequence",
            "protocol_steps",
            *(f"exposure_{field}" for field in EXPOSURE_FIELDS),
        )
    }
    return template, raw_exposure, details, protocol, fixed, original_ph, readout_id, reasons


def threshold_summary(points, threshold):
    if threshold is None:
        return {"status": "not_requested", "brackets_ph": None}
    unavailable = {
        "activity_threshold_percent": threshold,
        "brackets_ph": None,
        "status": "no_calibrated_curve",
    }
    grid = [point["ph"] for point in points]
    classifications = []
    calibration_records = set()
    for point in points:
        endpoint = point["endpoint"]
        if (
            endpoint["prediction"] is None
            or endpoint["unit"] != "percent"
            or endpoint["support_status"] != "supported"
            or endpoint["calibration_status"] != "calibrated"
            or endpoint["support"].get("fallback")
            or not endpoint.get("model_id")
        ):
            return unavailable
        try:
            interval = parse_uncertainty(endpoint.get("uncertainty")) or {}
        except ValueError:
            return unavailable
        lower, upper = interval.get("lower"), interval.get("upper")
        group_id = interval.get("independent_group_id")
        fingerprints = tuple(
            interval.get(key)
            for key in ("calibration_sha256", "final_registration_sha256", "frozen_model_sha256")
        )
        confidence = interval.get("level")
        if (
            lower is None
            or upper is None
            or confidence is None
            or not isinstance(group_id, str)
            or not group_id.strip()
            or any(
                not isinstance(value, str) or not SHA256.fullmatch(value) for value in fingerprints
            )
            or interval.get("scope") != "simultaneous_ph_grid"
            or interval.get("grid_ph") != grid
        ):
            return unavailable
        calibration_records.add((endpoint["model_id"], group_id, fingerprints, confidence))
        if lower >= threshold:
            classifications.append("meets")
        elif upper < threshold:
            classifications.append("below")
        else:
            classifications.append("indeterminate")
    if len(calibration_records) != 1:
        return unavailable
    evidence = grid_evidence(grid, grid, dict(zip(grid, classifications, strict=True)), "below")
    _, group_id, (calibration_sha256, registration_sha256, model_sha256), confidence = (
        calibration_records.pop()
    )
    return {
        "activity_threshold_percent": threshold,
        "status": "calibrated_grid_only",
        "brackets_ph": [crossing["ph"] for crossing in evidence["adjacent_crossings"]],
        "grid_status": classifications,
        "grid_evidence": evidence,
        "calibration_sha256": calibration_sha256,
        "final_registration_sha256": registration_sha256,
        "frozen_model_sha256": model_sha256,
        "independent_group_id": group_id,
        "simultaneous_coverage_level": confidence,
    }


def measured_activity_status(endpoint, threshold):
    interval = endpoint.get("observation_bounds")
    if interval is not None and interval["lower"] is None:
        endpoint = {**endpoint, "observation_bounds": {**interval, "lower": 0}}
    return measured_endpoint_status(endpoint, "minimum", threshold)


def grid_evidence(requested_ph, registered_ph, by_ph, failing_status):
    """Report the evaluated points and direction of crossings without interpolating."""
    decision_grid = sorted(set(requested_ph) | set(registered_ph))
    meets = sorted(ph for ph, status in by_ph.items() if status == "meets")
    fails = sorted(ph for ph, status in by_ph.items() if status == failing_status)
    indeterminate = sorted(set(by_ph) - set(meets) - set(fails))
    if not by_ph:
        status = "no_evaluated_points"
    elif meets and fails:
        status = "both_sides_evaluated"
    elif indeterminate:
        status = "partly_indeterminate" if meets or fails else "all_evaluated_indeterminate"
    else:
        status = "all_evaluated_meet" if meets else "all_evaluated_fail"
    decided = [
        idx for idx, ph in enumerate(decision_grid) if by_ph.get(ph) in ("meets", failing_status)
    ]
    adjacent, unresolved = [], []
    for left, right in pairwise(decided):
        ph_left, ph_right = decision_grid[left], decision_grid[right]
        if by_ph[ph_left] == by_ph[ph_right]:
            continue
        bracket = {
            "ph": [ph_left, ph_right],
            "from_status": by_ph[ph_left],
            "to_status": by_ph[ph_right],
        }
        interior = decision_grid[left + 1 : right]
        if interior:
            unresolved.append(
                {
                    **bracket,
                    "unevaluated_ph": [ph for ph in interior if ph not in by_ph],
                    "indeterminate_ph": [ph for ph in interior if ph in by_ph],
                }
            )
        else:
            adjacent.append(bracket)
    return {
        "status": status,
        "meets_ph": meets,
        "fails_ph": fails,
        "indeterminate_ph": indeterminate,
        "requested_ph_without_evaluation": sorted(set(requested_ph) - by_ph.keys()),
        "registered_ph_not_requested": sorted(set(registered_ph) - set(requested_ph)),
        "highest_evaluated_ph_meeting_threshold": max(meets, default=None),
        "adjacent_crossings": adjacent,
        "brackets_with_unresolved_points": unresolved,
    }


def observed_decision(requested_ph, registered_ph, rows, failing_status):
    evidence = grid_evidence(
        requested_ph, registered_ph, {row["ph"]: row["status"] for row in rows}, failing_status
    )
    return {
        "observed_brackets_ph": [crossing["ph"] for crossing in evidence["adjacent_crossings"]],
        "grid_evidence": evidence,
    }


def measured_panel_key(entry, construct_id, reference, protocol):
    provenance = entry.get("endpoint_provenance", entry.get("provenance")) or {}
    assay = provenance.get("assay_protocol")
    source_protocol = provenance.get("readout_protocol", {"source_reported_method": assay})
    key = (provenance.get("source"), provenance.get("ph_panel_id"), construct_id, assay)
    if (
        entry["endpoint_id"] == RESIDUAL
        and entry.get("scope", "endpoint") == "endpoint"
        and entry["unit"] == "percent"
        and entry["reference"] == reference
        and entry.get("measurement_kind") == "retained_fraction"
        and entry["calibration_status"] == "measured"
        and all(isinstance(field, str) and field.strip() for field in key)
        and equal_condition_value(protocol, source_protocol)
        and equal_condition_value(
            recovery_context(provenance), recovery_context({"readout_protocol": protocol})
        )
    ):
        return key
    return None


def registered_panel_grids(points, references, fixed_conditions, reference, protocol):
    # These contexts already satisfy the query's chain and optional construct identity.
    available = {
        row["evidence_case_id"]
        for row in points[0]["evidence_lookup"]["available_source_contexts"]
        if row.get("terminal_chemistry_status") != UNCONFIRMED_TERMINI
    }
    grids, scopes = defaultdict(set), defaultdict(set)
    for chains, _, case in references:
        if case["case_id"] not in available:
            continue
        conditions, _ = evidence_conditions_and_termini(case, chains)
        ph = conditions.pop("ph", None)
        if ph is None or not equal_condition_value(conditions, fixed_conditions):
            continue
        for entry in case["endpoints"]:
            key = measured_panel_key(entry, case.get("construct_id"), reference, protocol)
            if key is not None:
                grids[key].add(float(ph))
                scopes[key].add(case.get("sequence_match_scope"))
    return grids, scopes


def measured_threshold_panels(points, references, threshold, reference, protocol, fixed_conditions):
    """Summarize only the measured pH points of an explicitly registered assay panel."""
    if threshold is None or not protocol:
        return []
    panels = defaultdict(lambda: defaultdict(list))
    for point in points:
        for match in point["evidence_lookup"]["matching_source_reports"]:
            if match.get("terminal_chemistry_status") == UNCONFIRMED_TERMINI:
                continue
            for entry in match["source_report"]["endpoints"]:
                key = measured_panel_key(entry, match["construct_id"], reference, protocol)
                if (
                    key is not None
                    and entry["status"] in {"scored", "scored_interval", "raw_observation_only"}
                    and (entry["prediction"] is not None or entry["observation_bounds"] is not None)
                ):
                    status = measured_activity_status(entry, threshold)
                    panels[key][point["ph"]].append((match["evidence_case_id"], status))
    registered, scopes = registered_panel_grids(
        points, references, fixed_conditions, reference, protocol
    )
    result = []
    for key, registered_grid in registered.items():
        source, panel_id, construct_id, assay = key
        classified = []
        for ph, rows in sorted(panels[key].items()):
            ids, statuses = zip(*rows, strict=True)
            status = statuses[0] if len(set(statuses)) == 1 else "indeterminate"
            classified.append({"ph": ph, "status": status, "evidence_case_ids": sorted(set(ids))})
        registered_ph = sorted(registered_grid)
        result.append(
            {
                "source": source,
                "ph_panel_id": panel_id,
                "construct_id": construct_id,
                "assay_protocol": assay,
                "reference": reference,
                "activity_threshold_percent": threshold,
                "registered_grid_ph": registered_ph,
                "observed_grid": classified,
                **observed_decision(
                    [point["ph"] for point in points], registered_ph, classified, "below"
                ),
                **(
                    {"sequence_match_scope": SEQUENCE_STATUS}
                    if scopes[key] == {SEQUENCE_STATUS}
                    else {}
                ),
            }
        )
    return result


def measured_endpoint_status(endpoint, limit, threshold):
    value = endpoint["prediction"]
    if value is not None:
        lo = hi = value
        lower_inclusive = upper_inclusive = True
    else:
        interval = endpoint["observation_bounds"]
        lo, hi = interval["lower"], interval["upper"]
        lower_inclusive = interval["lower_inclusive"]
        upper_inclusive = interval["upper_inclusive"]
    if limit == "minimum":
        if lo is not None and lo >= threshold:
            return "meets"
        if hi is not None and (hi < threshold or (hi == threshold and not upper_inclusive)):
            return "below"
    else:
        if hi is not None and hi <= threshold:
            return "meets"
        if lo is not None and (lo > threshold or (lo == threshold and not lower_inclusive)):
            return "above"
    return "indeterminate"


def observed_profile_endpoints(case, chains):
    specs = case.get("endpoint_thresholds")
    require(isinstance(specs, list) and specs, "Provide endpoint_thresholds")
    output = {}
    for spec in specs:
        require(isinstance(spec, dict), "Each endpoint threshold must be an object")
        name = nonempty_text(spec.get("name"), "endpoint_thresholds.name")
        require(name not in output, f"Repeated threshold name {name!r}")
        require(spec.get("axis") in AXES, f"{name}: expected a registered score axis")
        require(spec.get("limit") in ("minimum", "maximum"), f"{name}: expected minimum or maximum")
        require(
            spec.get("measurement_kind") in ("raw", "retained_fraction"),
            f"{name}: expected raw or retained_fraction measurement",
        )
        site = spec.get("site")
        if site is not None:
            require(isinstance(site, dict), f"{name}: expected site coordinates")
            chain, start, end = (site.get(key) for key in ("chain_id", "start", "end"))
            require(
                isinstance(chain, str)
                and chain in chains
                and type(start) is int
                and type(end) is int
                and 1 <= start <= end <= len(chains[chain]),
                f"{name}: expected valid 1-based site coordinates",
            )
            site = {"chain_id": chain, "start": start, "end": end}
        recovery = recovery_context(spec)
        output[name] = {
            **{
                key: nonempty_text(spec.get(key), f"{name}.{key}")
                for key in (*MEASURED_ENDPOINT_FIELDS, "assay_protocol", "limit")
            },
            "threshold": finite_number(spec.get("threshold"), f"{name}.threshold"),
            "site": site,
            **({"recovery_context": recovery} if recovery else {}),
        }
    return output


def observed_endpoint_matches(entry, spec, mapping):
    site = entry["site"]
    entry_site = (
        {"chain_id": mapping[site["chain_id"]], "start": site["start"], "end": site["end"]}
        if site is not None
        else None
    )
    return (
        entry_site == spec["site"]
        and entry.get("site_localization_basis") not in UNRESOLVED_SITE_LOCALIZATION
        and all(entry[key] == spec[key] for key in MEASURED_ENDPOINT_FIELDS)
        and entry["endpoint_provenance"].get("assay_protocol") == spec["assay_protocol"]
        and equal_condition_value(
            recovery_context(entry["endpoint_provenance"]), spec.get("recovery_context", {})
        )
        and entry["status"] in {"scored", "scored_interval", "raw_observation_only"}
        and (entry["prediction"] is not None or entry["observation_bounds"] is not None)
    )


def total_score_request(case, specs):
    threshold = case.get("minimum_total_negative_score")
    if threshold is None:
        return None, None, set()
    threshold = finite_number(threshold, "minimum_total_negative_score")
    require(-100 <= threshold <= 0, "Minimum total negative score must be in [-100, 0]")
    weights = weights_for(case.get("weights", DEFAULT_WEIGHTS), AXES)
    eligible = {
        name: spec
        for name, spec in specs.items()
        if spec["measurement_kind"] == "retained_fraction" and spec["site"] is None
    }
    require(
        len({spec["reference"] for spec in eligible.values()}) == 1,
        "A minimum total score requires measured retention assays with one reference definition",
    )
    identities = {
        (spec["axis"], spec["endpoint_id"], spec["unit"], spec["assay_protocol"])
        for spec in eligible.values()
    }
    require(
        len(identities) == len({identity[0] for identity in identities}),
        "Select a single retention assay per total score axis",
    )
    return threshold, weights, set(eligible)


def total_score_status(index, threshold):
    point = index["negative_score"]
    interval = index.get("negative_score_bounds") or index.get("partial_score_bounds")
    if point is None and interval is None:
        return "indeterminate"
    bounds = (point,) if point is not None else (interval["lower"], interval["upper"])
    # Treat nonzero gaps of a few floating-point ulps as unresolved.
    tolerance = 8 * math.ulp(100.0)
    if any(0 < abs(bound - threshold) <= tolerance for bound in bounds):
        return "indeterminate"
    return measured_endpoint_status(
        {"prediction": point, "observation_bounds": interval}, "minimum", threshold
    )


def measured_case_grid(cases_by_ph, grid, failing_status):
    rows = []
    for ph in grid:
        cases = cases_by_ph.get(ph, [])
        statuses = {row["status"] for row in cases}
        status = statuses.pop() if statuses in ({"meets"}, {failing_status}) else "indeterminate"
        rows.append({"ph": ph, "status": status, "evidence_cases": cases})
    return rows


def joint_measured_case(case_id, required, measurements):
    statuses = {}
    contexts = {}
    for name in required:
        rows = measurements.get(name, ())
        distinct = {status for status, _, _ in rows}
        statuses[name] = distinct.pop() if len(distinct) == 1 else "indeterminate"
        contexts.update((position, source) for _, position, source in rows)
    if any(name not in measurements for name in required):
        status = "missing_measurements"
    elif issue := measurement_context_issue(list(contexts.values()), require_link=True):
        status = issue
    elif any(value in ("below", "above") for value in statuses.values()):
        status = "fails"
    elif all(value == "meets" for value in statuses.values()):
        status = "meets"
    else:
        status = "indeterminate"
    return {"evidence_case_id": case_id, "status": status, "endpoint_statuses": statuses}


def build_observed_profile(case, references):
    """Use only the raw measurements from one explicitly selected source exposure panel."""
    name = text_field(case, "case_id")
    source = nonempty_text(case.get("source"), "source")
    panel = nonempty_text(case.get("ph_panel_id"), "ph_panel_id")
    construct = nonempty_text(case.get("construct_id"), "construct_id")
    selected = case.get("evidence_case_id")
    if selected is not None:
        nonempty_text(selected, "evidence_case_id")
    fixed = condition_values(read_conditions(case))
    require("ph" not in fixed, "Use ph_values for the pH grid")
    require(
        {"temperature_c", "duration_h"} <= fixed.keys(),
        "The measured pH sweep requires fixed temperature_c and duration_h",
    )
    grid = set(ph_grid(case))
    chains = sequence_chains(case)
    require(chains, "A measured pH sweep requires chain sequences")
    query_copies = chain_copy_numbers(case)
    fixed_exposure, query_termini = evidence_conditions_and_termini(case, chains)
    specs = observed_profile_endpoints(case, chains)
    total_threshold, total_weights, total_endpoints = total_score_request(case, specs)
    joint_required = case.get("joint_required_endpoints")
    if joint_required is not None:
        require(
            isinstance(joint_required, list)
            and len(joint_required) >= 2
            and all(isinstance(name, str) and name in specs for name in joint_required)
            and len(set(joint_required)) == len(joint_required),
            "joint_required_endpoints must name at least two distinct endpoint thresholds",
        )
    registered = set()
    registered_by_endpoint = {key: set() for key in specs}
    measured = {key: defaultdict(list) for key in specs}
    joint = defaultdict(list)
    total_cases = defaultdict(list)
    risks = []
    scopes = set()
    for ref_chains, source_copies, candidate in references:
        if candidate.get("construct_id") != construct:
            continue
        conditions, source_termini = evidence_conditions_and_termini(candidate, ref_chains)
        ph = conditions.pop("ph", None)
        if ph is None or not equal_condition_value(conditions, fixed_exposure):
            continue
        mapping = reference_chain_mapping(ref_chains, chains)
        if mapping is None or not chain_copies_match(mapping, source_copies, query_copies):
            continue
        if terminal_match_status(mapping, source_termini, query_termini) != "matched":
            continue
        entries = [
            entry
            for entry in candidate["endpoints"]
            if entry["provenance"].get("source") == source
            and entry["provenance"].get("ph_panel_id") == panel
        ]
        if not entries:
            continue
        registered.add(ph)
        report = build_risk_report({**candidate, "endpoints": entries})
        requested = ph in grid and (selected is None or candidate["case_id"] == selected)
        if requested:
            scopes.add(candidate.get("sequence_match_scope"))
            risks.append({**report, "case_id": f"evidence:{candidate['case_id']}"})
        case_measurements = defaultdict(list)
        score_rows = []
        for position, entry in enumerate(report["endpoints"]):
            matching = set()
            for key, spec in specs.items():
                if observed_endpoint_matches(entry, spec, mapping):
                    registered_by_endpoint[key].add(ph)
                    if not requested:
                        continue
                    matching.add(key)
                    provenance = entry["endpoint_provenance"]
                    status = measured_endpoint_status(entry, spec["limit"], spec["threshold"])
                    measured[key][ph].append(
                        {
                            "evidence_case_id": candidate["case_id"],
                            "source_locator": provenance.get("source_locator"),
                            "value": entry["prediction"],
                            "observation_bounds": entry["observation_bounds"],
                            "status": status,
                        }
                    )
                    if joint_required is not None and key in joint_required:
                        case_measurements[key].append((status, position, provenance))
            if matching & total_endpoints:
                score_rows.append(entry)
        if not requested:
            continue
        if joint_required is not None:
            joint[ph].append(
                joint_measured_case(candidate["case_id"], joint_required, case_measurements)
            )
        if total_threshold is not None:
            index = signed_index(score_rows, AXES, total_weights)
            total_cases[ph].append(
                {
                    "evidence_case_id": candidate["case_id"],
                    "status": total_score_status(index, total_threshold),
                    "index": index,
                }
            )
    registered_ph = sorted(registered)
    endpoints = []
    for key, spec in specs.items():
        rows = []
        for ph, observations in sorted(measured[key].items()):
            statuses = {item["status"] for item in observations}
            status = statuses.pop() if len(statuses) == 1 else "indeterminate"
            rows.append({"ph": ph, "status": status, "observations": observations})
        endpoints.append(
            {
                "name": key,
                **spec,
                "registered_grid_ph": sorted(registered_by_endpoint[key]),
                "observed_grid": rows,
                **observed_decision(
                    grid, registered_ph, rows, "below" if spec["limit"] == "minimum" else "above"
                ),
            }
        )
    profile = {
        "case_id": name,
        "source": source,
        "ph_panel_id": panel,
        "construct_id": construct,
        "fixed_conditions": fixed,
        "registered_grid_ph": registered_ph,
        "endpoints": endpoints,
        **({"sequence_match_scope": SEQUENCE_STATUS} if scopes == {SEQUENCE_STATUS} else {}),
    }
    if joint_required is not None:
        joint_grid = measured_case_grid(joint, sorted(joint), "fails")
        profile["joint_threshold"] = {
            "required_endpoints": joint_required,
            "observed_grid": joint_grid,
            **observed_decision(grid, registered_ph, joint_grid, "fails"),
        }
    if total_threshold is not None:
        decision_grid = sorted(grid | registered)
        total_grid = measured_case_grid(total_cases, decision_grid, "below")
        profile["total_score_threshold"] = {
            "minimum_total_negative_score": total_threshold,
            "weights": total_weights,
            "endpoint_threshold_names": sorted(total_endpoints),
            "observed_grid": total_grid,
            **observed_decision(
                grid, registered_ph, [row for row in total_grid if row["evidence_cases"]], "below"
            ),
        }
    return profile, risks


def observed_profile_batch(cases, evidence_library):
    require(
        isinstance(cases, list) and cases and all(isinstance(case, dict) for case in cases),
        "Cases must be a nonempty list of objects",
    )
    require(
        len({text_field(case, "case_id") for case in cases}) == len(cases),
        "Case IDs must be unique",
    )
    references = evidence_references(evidence_library)
    profiles, risks = zip(
        *(build_observed_profile(case, references) for case in cases), strict=True
    )
    reports = {report["case_id"]: report for batch in risks for report in batch}
    for case, observed in zip(cases, profiles, strict=True):
        if "physchem" in case:
            computed, computed_risks = build_physchem_profile(case)
            observed["physchem_points"] = computed["points"]
            require(
                not reports.keys() & {item["case_id"] for item in computed_risks},
                "Physicochemical grid IDs must differ from the source report IDs",
            )
            reports.update((item["case_id"], item) for item in computed_risks)
    return {
        "schema_version": 1,
        "scope": "Measured endpoint thresholds within explicitly registered source panels.",
        "profiles": list(profiles),
    }, list(reports.values())


def build_physchem_profile(case):
    case_id = text_field(case, "case_id")
    chains = sequence_chains(case)
    require(chains, "A physicochemical pH sweep requires chain sequences")
    require(not case.get("exposure_id"), "Provide explicit conditions for a model-free pH sweep")
    conditions = dict(read_conditions(case))
    scalars, details = parse_exposure(case)
    for field, value in scalars.items():
        field = field.removeprefix("exposure_")
        key = EXPOSURE_NUMBERS.get(field, field)
        if field in EXPOSURE_NUMBERS or field == "ph":
            value = finite_number(value, f"exposure.{field}")
        require(
            equal_condition_value(conditions.setdefault(key, value), value),
            f"Conflicting physicochemical exposure value for {key}",
        )
    for field, value in details.items():
        require(
            equal_condition_value(conditions.setdefault(field, value), value),
            f"Conflicting physicochemical exposure metadata for {field}",
        )
    require("ph" not in conditions, "Use ph_values for the physicochemical pH grid")
    require(
        not case.get("endpoints"), "A calculated pH grid needs point-specific measured evidence"
    )
    require(
        not case.get("protocol_steps"),
        "A physicochemical pH sweep uses a single explicit exposure stage",
    )
    points, reports = [], []
    for number, ph in enumerate(ph_grid(case), 1):
        point_id = f"{case_id}-{number:03d}"
        point = {
            **case,
            "case_id": point_id,
            "conditions": {**conditions, "condition_id": point_id, "ph": ph},
            "physchem": case.get("physchem", {}),
        }
        report = build_risk_report(point)
        reports.append(report)
        points.append(
            {
                "condition_id": point_id,
                "ph": ph,
                "physchem": report["physchem"],
                "sequence_annotations": report["sequence_annotations"],
            }
        )
    return {
        "case_id": case_id,
        "scope": "Physicochemical calculations on an explicit pretreatment pH grid.",
        "fixed_conditions": conditions,
        "points": points,
    }, reports


def physchem_profile_batch(cases):
    require(
        isinstance(cases, list) and cases and all(isinstance(case, dict) for case in cases),
        "Cases must be a nonempty list of objects",
    )
    require(
        len({text_field(case, "case_id") for case in cases}) == len(cases),
        "Case IDs must be unique",
    )
    profiles, risks = zip(*(build_physchem_profile(case) for case in cases), strict=True)
    return {
        "schema_version": 1,
        "scope": "Model-free physicochemical profiles.",
        "profiles": list(profiles),
    }, [risk for batch in risks for risk in batch]


def build_profile(case, index, recorded_chains, cache, references=None, *, buffer_overlay=None):
    from predict_integrity_endpoints import predict_case

    name = text_field(case, "case_id")
    text_field(case, "denominator")
    require(
        case.get("readout_id") or case.get("readout_protocol"),
        "A reviewed readout_id or readout_protocol is required",
    )
    key = tuple(text_field(case, field) for field in TASK_FIELDS)
    require(
        key == (RESIDUAL, "enzyme", "percent"),
        "The pH profile requires the alkali residual activity endpoint in percent",
    )
    case, chains = query_chains(case, recorded_chains)
    query_copies = chain_copy_numbers(case)
    query_termini = chain_termini(case)
    risk_chains = [
        {
            "chain_id": chain,
            "sequence": seq,
            **({"copy": query_copies[chain]} if chain in query_copies else {}),
            **({"termini": query_termini[chain]} if chain in query_termini else {}),
        }
        for chain, seq in chains.items()
    ]
    grid = ph_grid(case)
    threshold = case.get("activity_threshold_percent")
    if threshold is not None:
        threshold = finite_number(threshold, "activity_threshold_percent")
        require(0 <= threshold <= 100, "Activity threshold must be a percentage from 0 to 100")
    cohort = index[key][1] if key in index else []
    template, exposure, details, protocol, fixed, original_ph, readout, reasons = sweep_template(
        case, cohort
    )
    measured_protocol = protocol
    if "readout_id_does_not_match_supplied_protocol" in reasons:
        measured_protocol = {}
    composition = composition_checks(chains)
    # The model gets the original buffer constituents and the requested pH as separate fields.
    sweep_details = dict(details)
    if isinstance(sweep_details.get("buffer"), str):
        sweep_details["buffer"] = PH_MENTION.sub("", sweep_details["buffer"]).strip(" ,;()")
    fixed_conditions = {EXPOSURE_NUMBERS[field]: value for field, value in fixed.items()}
    if exposure.get("alkali"):
        fixed_conditions["alkali"] = exposure["alkali"]
    evidence_conditions = {**details, **fixed_conditions, "ph": None}
    fixed_measured_conditions, _ = evidence_conditions_and_termini(
        {"chains": risk_chains, "conditions": evidence_conditions}, chains
    )
    points, risks = [], []
    for number, ph in enumerate(grid, 1):
        point_id = f"{name}-{number:03d}"
        if ph == original_ph and case.get("exposure_id"):
            request = {**template, "case_id": point_id, "exposure_id": case["exposure_id"]}
        else:
            request = {
                **template,
                "case_id": point_id,
                "exposure": {**exposure, "ph": ph},
                "exposure_metadata": sweep_details,
            }
        endpoint = predict_case(
            request,
            index,
            recorded_chains,
            cache,
            buffer_overlay=buffer_overlay,
            buffer_exposure_id=case.get("exposure_id"),
        )
        condition = {
            "condition_id": point_id,
            "ph": ph,
            **fixed_conditions,
        }
        risk_case = {
            "case_id": point_id,
            "conditions": condition,
            "chains": risk_chains,
            "endpoints": [{**endpoint, "condition_id": point_id}],
            "include_total": True,
        }
        if "physchem" in case:
            risk_case.update(
                physchem=case["physchem"],
                conditions={**sweep_details, **condition},
                **{
                    key: case[key]
                    for key in (
                        "construct_id",
                        "molecular_form",
                        "measurement_state",
                        "recovery_protocol",
                    "sequence_match_scope",
                    )
                    if key in case
                },
            readout_protocol=protocol,
            )
        risk = build_risk_report(risk_case)
        point = {
            "condition_id": point_id,
            "ph": ph,
            "endpoint": endpoint,
            "negative_indices": risk["indices"],
            "sequence_annotations": risk["sequence_annotations"],
            **({"physchem": risk["physchem"]} if "physchem" in risk else {}),
        }
        if references is not None:
            point["evidence_lookup"] = evidence_lookup(
                {
                    **risk_case,
                    "construct_id": case.get("construct_id"),
                    "evidence_case_id": case.get("evidence_case_id"),
                    "conditions": {**details, **condition},
                },
                references,
            )
        points.append(point)
        risks.append(risk)
    return {
        "case_id": name,
        "assay": {
            "task_id": key[0],
            "denominator": case["denominator"],
            "readout_id": readout,
            "readout_protocol": protocol,
        },
        "scope": "Development estimates on a pretreatment pH grid with fixed conditions.",
        "fixed_exposure": {**{k: v for k, v in exposure.items() if k != "ph"}, **fixed},
        "fixed_exposure_metadata": sweep_details,
        "composition": composition,
        "points": points,
        "threshold": threshold_summary(points, threshold),
        **(
            {
                "measured_threshold_panels": measured_threshold_panels(
                    points,
                    references,
                    threshold,
                    case["denominator"],
                    measured_protocol,
                    fixed_measured_conditions,
                )
            }
            if references is not None
            else {}
        ),
        "source_exposure_id": case.get("exposure_id"),
    }, risks


def profile_batch(
    cases,
    models=MODELS,
    views=WORK / "views",
    embeddings=(),
    evidence_library=None,
    *,
    buffer_overlay=None,
):
    from predict_integrity_endpoints import (
        load_bundle,
        load_residual_buffer_overlay,
        verified_embeddings,
    )

    require(
        isinstance(cases, list) and cases and all(isinstance(case, dict) for case in cases),
        "Cases must be a nonempty list of objects",
    )
    require(
        len({text_field(case, "case_id") for case in cases}) == len(cases),
        "Case IDs must be unique",
    )
    bundle, index, chains = load_bundle(models, views)
    cache = verified_embeddings(embeddings, bundle)
    overlay, overlay_hash = load_residual_buffer_overlay(index, views, buffer_overlay)
    references = evidence_references(evidence_library) if evidence_library is not None else None
    built = [
        build_profile(case, index, chains, cache, references, buffer_overlay=overlay)
        for case in cases
    ]
    risks = [risk for _, profile_risks in built for risk in profile_risks]
    source_reports = {}
    for profile, _ in built:
        for point in profile["points"]:
            for match in point.get("evidence_lookup", {}).get("matching_source_reports", []):
                source_id = f"evidence:{match['evidence_case_id']}"
                source_reports[source_id] = {**match["source_report"], "case_id": source_id}
    require(
        not source_reports.keys() & {risk["case_id"] for risk in risks},
        "Query IDs must differ from evidence IDs prefixed with evidence:",
    )
    return {
        "schema_version": 1,
        "model_bundle_sha256": digest(models),
        **({"buffer_overlay_sha256": overlay_hash} if overlay_hash else {}),
        "profiles": [profile for profile, _ in built],
    }, [*risks, *source_reports.values()]


def write_points(profiles, path):
    fields = (
        "case_id",
        "condition_id",
        "ph",
        "residual_activity_percent",
        "support_status",
        "calibration_status",
        "model_id",
        "physicochemical_score",
        "function_score",
        "total_score",
        "joint_formulation_observations_at_query_ph",
        "same_temperature_duration_observed_ph",
        "formulation_metadata_basis",
        "query_buffer_status",
    )
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, delimiter="\t", lineterminator="\n", fieldnames=fields)
        writer.writeheader()
        for profile in profiles:
            for point in profile["points"]:
                e = point["endpoint"]
                indices = point["negative_indices"]
                support = e["support"]
                matched = support.get("training_at_same_temperature_and_duration", {})
                formulation = support.get("reviewed_formulation_support", {})
                writer.writerow(
                    {
                        "case_id": profile["case_id"],
                        "condition_id": point["condition_id"],
                        "ph": point["ph"],
                        "residual_activity_percent": e["prediction"],
                        "joint_formulation_observations_at_query_ph": formulation.get(
                            "also_same_readout_and_denominator", {}
                        ).get("observations_at_query_ph"),
                        "same_temperature_duration_observed_ph": (
                            json.dumps(matched["observed_ph"]) if "observed_ph" in matched else None
                        ),
                        "formulation_metadata_basis": formulation.get("formulation_metadata_basis"),
                        "query_buffer_status": formulation.get("query_buffer_status"),
                        **{
                            key: e.get(key)
                            for key in ("support_status", "calibration_status", "model_id")
                        },
                        **{
                            f"{key}_score": value["negative_score"]
                            for key, value in indices.items()
                        },
                    }
                )


def write_physchem_points(profiles, path):
    fields = (
        "case_id",
        "condition_id",
        "ph",
        "chain_id",
        "net_charge_e",
        "delta_charge_e",
        "net_charge_per_100_residues_e",
        "estimated_isoelectric_point_ph",
        "charge_status",
        "structure_status",
        "assembly_status",
        "kinetics_status",
    )
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, delimiter="\t", lineterminator="\n", fieldnames=fields)
        writer.writeheader()
        for profile in profiles:
            for point in profile["points"]:
                physchem = point["physchem"]
                for chain, charge in physchem["charge"]["chains"].items():
                    writer.writerow(
                        {
                            "case_id": profile["case_id"],
                            "condition_id": point["condition_id"],
                            "ph": point["ph"],
                            "chain_id": chain,
                            **{field: charge[field] for field in fields[4:8]},
                            "charge_status": charge["status"],
                            "structure_status": physchem["structure"]["physical_shape"]["status"],
                            "assembly_status": physchem["structure"]["physical_assembly"]["status"],
                            "kinetics_status": physchem["kinetics"]["status"],
                        }
                    )


def main():
    from alkali_risk_score import write_table

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cases", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--models", type=Path, default=MODELS)
    parser.add_argument("--views", type=Path, default=WORK / "views")
    parser.add_argument("--embedding", action="append", default=[])
    parser.add_argument("--points-tsv", type=Path)
    parser.add_argument("--risk-tsv", type=Path)
    source = parser.add_mutually_exclusive_group()
    source.add_argument("--evidence-library", type=Path)
    source.add_argument(
        "--evidence-catalog", type=Path, help="Local SQLite public reference catalog"
    )
    parser.add_argument("--buffer-overlay", type=Path, help="Reviewed exposure buffer metadata TSV")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument(
        "--measured-only", action="store_true", help="Read thresholds from registered source panels"
    )
    mode.add_argument(
        "--physchem-only",
        action="store_true",
        help="Calculate physicochemical pH profiles without models",
    )
    args = parser.parse_args()
    if args.measured_only and (
        not (args.evidence_library or args.evidence_catalog) or args.points_tsv
    ):
        parser.error("--measured-only needs an evidence source and supports --risk-tsv")
    if args.physchem_only and (args.evidence_library or args.evidence_catalog):
        parser.error(
            "Use --measured-only with per-case physchem options to overlay source evidence"
        )
    outputs = [path for path in (args.output, args.points_tsv, args.risk_tsv) if path is not None]
    protected = {args.cases.resolve(), args.models.resolve(), DEFAULT_BUFFER_OVERLAY.resolve()}
    if args.buffer_overlay is not None:
        protected.add(args.buffer_overlay.resolve())
    for path in (args.evidence_library, args.evidence_catalog):
        if path is not None:
            protected.add(path.resolve())
    require(
        not protected & {path.resolve() for path in outputs}
        and len({path.resolve() for path in outputs}) == len(outputs)
        and not any(path.resolve().is_relative_to(args.views.resolve()) for path in outputs),
        "Use distinct output paths outside the views directory",
    )
    case_bytes = args.cases.read_bytes()
    evidence_bytes = (
        args.evidence_library.read_bytes() if args.evidence_library is not None else None
    )
    cases = json.loads(case_bytes)
    require(
        isinstance(cases, list) and all(isinstance(case, dict) for case in cases),
        "Cases must be a list of objects",
    )
    cases, structure_inputs = resolve_structure_paths(cases, args.cases.resolve().parent)
    require(
        not structure_inputs & {path.resolve() for path in outputs},
        "Use distinct outputs and coordinate inputs",
    )
    evidence_library = json.loads(evidence_bytes) if evidence_bytes is not None else None
    fingerprint = None
    if args.evidence_catalog is not None:
        evidence_library, fingerprint, inputs = load_reference_catalog(args.evidence_catalog)
        require(
            not output_overlaps_inputs(outputs, inputs | protected),
            "Use output paths separate from the catalog and its registered inputs",
        )
    if args.physchem_only:
        result, risks = physchem_profile_batch(cases)
        result["input_sha256"] = {"cases": sha256(case_bytes).hexdigest()}
    elif args.measured_only:
        result, risks = observed_profile_batch(cases, evidence_library)
        result["input_sha256"] = {
            "cases": sha256(case_bytes).hexdigest(),
            **(
                {"evidence_library": sha256(evidence_bytes).hexdigest()}
                if evidence_bytes is not None
                else {}
            ),
        }
    else:
        result, risks = profile_batch(
            cases,
            args.models,
            args.views,
            args.embedding,
            evidence_library,
            buffer_overlay=args.buffer_overlay,
        )
    if fingerprint is not None:
        result["reference_catalog"] = {
            "payload_sha256": fingerprint,
            "registered_records": len(evidence_library),
            "sequence_match_scope": SEQUENCE_STATUS,
        }
    for output in outputs:
        output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    if args.points_tsv:
        write = write_physchem_points if args.physchem_only else write_points
        write(result["profiles"], args.points_tsv)
    if args.risk_tsv:
        write_table(risks, args.risk_tsv)


if __name__ == "__main__":
    main()
