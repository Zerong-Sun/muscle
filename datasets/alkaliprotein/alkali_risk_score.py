"""Report sequence review windows and signed endpoint deficits under a stated exposure.

Local motif priorities are ordinal review prompts. The signed endpoint scale is
zero for complete retention or success and minus 100 for complete loss or failure.
An explicitly requested aggregate uses policy weights, not fitted coefficients.
Available measured components can bound an incomplete weighted aggregate.
"""

import argparse
import csv
import json
import math
from collections import Counter
from itertools import groupby
from pathlib import Path

from alkali_physchem import build_physchem_report, physchem_table_rows, resolve_structure_paths
from integrity_scores import (
    AXES,
    build_scorecard,
    finite_number,
    nonempty_text,
    parse_uncertainty,
    weights_for,
)
from reference_evidence_catalog import load_reference_catalog, output_overlaps_inputs

FUNCTION_AXIS = AXES[-1]
UNSEQUENCED_MATERIAL = "unsequenced_material"
RETENTION_SCALES = {"fraction": 1, "percent": 100}
CANONICAL = set("ACDEFGHIKLMNPQRSTVWY")
ALLOWED = CANONICAL | {"X"}
PHYSICOCHEMICAL = AXES[:-1]
DEFAULT_WEIGHTS = dict(zip(AXES, (0.144, 0.144, 0.072, 0.24, 0.4), strict=True))
SOURCE_DEAMIDATION = "https://pubmed.ncbi.nlm.nih.gov/1939272/"
SOURCE_SEQUENCE_CONTEXT = "https://pmc.ncbi.nlm.nih.gov/articles/PMC3105245/"
SOURCE_AMMONIA_CLEAVAGE = "https://doi.org/10.1046/j.1399-3011.2003.00089.x"
CANDIDATE_FRAGMENT_ASSIGNMENT = "candidate_fragment_assignment"
AMBIGUOUS_REPORTER_PEPTIDE = "ambiguous_reporter_peptide"
UNRESOLVED_SITE_LOCALIZATION = {CANDIDATE_FRAGMENT_ASSIGNMENT, AMBIGUOUS_REPORTER_PEPTIDE}
TERMINI_ALIASES = {
    "free carboxylate": "free carboxyl",
    "n-acetyl": "acetyl",
    "n-acetylated": "acetyl",
    "c-amidated": "amide",
    "amidated": "amide",
}
UNCONFIRMED_TERMINI = "source_termini_not_specified_in_query"
SOURCE_CONTEXT_FIELDS = (
    "source",
    "run_id",
    "source_batch_id",
    "sample_id",
    "control_id",
    "control_evidence_case_id",
    "comparator_case_id",
    "matched_ph5_5_run",
)
TABLE_FIELDS = (
    "case_id",
    "condition_id",
    "ph",
    "naoh_m",
    "temperature_c",
    "duration_h",
    "section",
    "mechanism_or_axis",
    "chain_id",
    "start",
    "end",
    "context_start",
    "context_end",
    "context_sequence",
    "negative_score",
    "review_priority",
    "status",
    "calibration_status",
    "evidence",
    "native_value",
    "native_unit",
    "reference",
    "native_uncertainty_lower",
    "native_uncertainty_upper",
    "source",
    "endpoint_id",
    "observation_text",
    "native_observation_lower",
    "native_observation_upper",
    "native_observation_lower_inclusive",
    "native_observation_upper_inclusive",
    "negative_score_lower",
    "negative_score_upper",
    "negative_score_lower_inclusive",
    "negative_score_upper_inclusive",
    "endpoint_condition_id",
    "source_locator",
    "assay_protocol",
    "construct_id",
    "construct_name",
    "negative_site_damage_pp",
    "localization",
    "alkali",
    "negative_site_damage_pp_lower",
    "negative_site_damage_pp_upper",
    "negative_site_damage_pp_lower_inclusive",
    "negative_site_damage_pp_upper_inclusive",
    "scope",
    "measurement_kind",
    "partial_score_lower",
    "partial_score_upper",
    "partial_score_lower_inclusive",
    "partial_score_upper_inclusive",
    "partial_score_known_weight_fraction",
    "partial_score_components_json",
    "partial_score_unresolved_axes_json",
    "source_observation_id",
    "site_localization_basis",
    "candidate_sites_json",
    "sequence_match_scope",
    "recovery_context_json",
)


def sequence_chains(case):
    chains = case.get("chains")
    if case.get("sequence_match_scope") == UNSEQUENCED_MATERIAL:
        if chains is not None or case.get("sequence") is not None:
            raise ValueError("Unsequenced material cannot declare chain sequences")
        return {}
    if chains is None:
        chains = [{"chain_id": "A", "sequence": case.get("sequence")}]
    elif "sequence" in case:
        raise ValueError("Specify either sequence or chains")
    if (
        not isinstance(chains, list)
        or not chains
        or not all(isinstance(chain, dict) for chain in chains)
    ):
        raise ValueError("chains must be a nonempty list of objects")
    result = {}
    for chain in chains:
        name = nonempty_text(chain.get("chain_id"), "chain_id")
        sequence = "".join(nonempty_text(chain.get("sequence"), "sequence").upper().split())
        if name in result or not set(sequence) <= ALLOWED:
            raise ValueError("Duplicate chain ID or unsupported sequence symbol")
        result[name] = sequence
    return result


def read_conditions(case):
    conditions = case.get("conditions", {})
    if not isinstance(conditions, dict):
        raise ValueError("conditions must be an object")
    if "condition_id" in conditions:
        nonempty_text(conditions["condition_id"], "conditions.condition_id")
    if conditions.get("alkali") is not None:
        nonempty_text(conditions["alkali"], "conditions.alkali")
    for name in ("ph", "temperature_c", "duration_h", "naoh_m", "cycles"):
        if conditions.get(name) is not None:
            value = finite_number(conditions[name], f"conditions.{name}")
            if name in {"duration_h", "naoh_m", "cycles"} and value < 0:
                raise ValueError(f"conditions.{name} must be nonnegative")
    return conditions


def composition_checks(chains):
    checks = []
    for name, sequence in chains.items():
        composition = Counter(sequence)
        common, count = composition.most_common(1)[0]
        fraction = count / len(sequence)
        checks.append(
            {
                "chain_id": name,
                "length": len(sequence),
                "most_common_residue": common,
                "most_common_fraction": fraction,
                "acidic_residue_fraction": (composition["D"] + composition["E"]) / len(sequence),
                "composition_flags": [
                    flag
                    for flag, present in (
                        ("predominantly_single_residue", fraction >= 0.8),
                        ("ambiguous_residue", composition["X"] > 0),
                    )
                    if present
                ],
            }
        )
    return checks


def coordinates(chain, sequence, first, last):
    left, right = max(1, first - 4), min(len(sequence), last + 4)
    return {
        "chain_id": chain,
        "start": first,
        "end": last,
        "context_start": left,
        "context_end": right,
        "context_sequence": sequence[left - 1 : right],
    }


def review_row(chain, sequence, first, last, mechanism, priority, evidence, sources=()):
    return {
        **coordinates(chain, sequence, first, last),
        "mechanism_or_axis": mechanism,
        "negative_score": None,
        "review_priority": priority,
        "status": "sequence_review_only",
        "evidence": evidence,
        "sources": list(sources),
    }


def acidic_windows(sequence, width=8):
    start = end = 0
    for first in range(len(sequence) - width + 1):
        window = sequence[first : first + width]
        if window.count("D") + window.count("E") >= 6:
            if end and first + 1 > end + 1:
                yield start, end
                start = 0
            start = start or first + 1
            end = first + width
    if end:
        yield start, end


def review_sequences(chains, conditions):
    rows = []
    neutral_or_alkaline = conditions.get("ph") is None or conditions["ph"] >= 7
    ammonia = (conditions.get("alkali") or "").strip().casefold() in {
        "ammonia",
        "ammonium hydroxide",
        "nh3",
        "nh4oh",
    }
    for name, sequence in chains.items():
        first = 1
        for _, run in groupby(sequence):
            length = sum(1 for _ in run)
            if length >= 6:
                rows.append(
                    review_row(
                        name,
                        sequence,
                        first,
                        first + length - 1,
                        "repetitive_sequence",
                        -1,
                        "Single-residue run. Review folding and sequence-domain applicability.",
                    )
                )
            first += length
        for first, last in acidic_windows(sequence):
            rows.append(
                review_row(
                    name,
                    sequence,
                    first,
                    last,
                    "acidic_composition_window",
                    -1,
                    "D/E-rich window. Review its local charge and structural environment.",
                )
            )
        if neutral_or_alkaline:
            for index in range(len(sequence) - 1):
                motif = sequence[index : index + 2]
                if motif == "NG":
                    rows.append(
                        review_row(
                            name,
                            sequence,
                            index + 1,
                            index + 1,
                            "asn_deamidation_context",
                            -2,
                            "Asn-Gly context from peptide studies. "
                            "Site-specific evidence would be needed for this exposure.",
                            (SOURCE_DEAMIDATION, SOURCE_SEQUENCE_CONTEXT),
                        )
                    )
                elif motif == "NP" and ammonia:
                    rows.append(
                        review_row(
                            name,
                            sequence,
                            index + 1,
                            index + 2,
                            "asn_pro_ammonia_cleavage_context",
                            -2,
                            "N–P bond for review under ammonia exposure. "
                            "Site-specific cleavage extent requires a matched assay.",
                            (SOURCE_AMMONIA_CLEAVAGE,),
                        )
                    )
    return rows


def validate_site_anchor(anchor, chain, sequence, first, last):
    """Check the endpoint against a source peptide and its local site coordinates."""
    if not isinstance(anchor, dict) or anchor.get("chain_id") != chain:
        raise ValueError("provenance.site_anchor must identify the same chain as the endpoint site")
    peptide = nonempty_text(
        anchor.get("peptide_sequence"), "provenance.site_anchor.peptide_sequence"
    ).upper()
    start = anchor.get("peptide_start")
    site_start = anchor.get("site_start_in_peptide")
    site_end = anchor.get("site_end_in_peptide")
    if (
        type(start) is not int
        or not 1 <= start <= len(sequence) - len(peptide) + 1
        or type(site_start) is not int
        or type(site_end) is not int
        or not 1 <= site_start <= site_end <= len(peptide)
    ):
        raise ValueError("provenance.site_anchor requires valid 1-based inclusive coordinates")
    if sequence[start - 1 : start - 1 + len(peptide)] != peptide:
        raise ValueError("provenance.site_anchor peptide differs from the stated construct")
    if (start + site_start - 1, start + site_end - 1) != (first, last):
        raise ValueError("Endpoint site coordinates disagree with provenance.site_anchor")


def endpoint_site(entry, chains):
    site = entry.get("site")
    provenance = entry.get("provenance")
    anchor = provenance.get("site_anchor") if isinstance(provenance, dict) else None
    if site is None:
        if anchor is not None:
            raise ValueError("provenance.site_anchor requires an endpoint site")
        return None, []
    name = site.get("chain_id")
    first, last = site.get("start"), site.get("end")
    if (
        name not in chains
        or type(first) is not int
        or type(last) is not int
        or not 1 <= first <= last <= len(chains[name])
    ):
        raise ValueError("Endpoint site must map to 1-based inclusive chain coordinates")
    reference = nonempty_text(site.get("sequence"), "site.sequence").upper()
    if reference != chains[name][first - 1 : last]:
        raise ValueError("Endpoint site sequence differs from the stated construct")
    candidates = []
    if anchor is not None:
        validate_site_anchor(anchor, name, chains[name], first, last)
        peptide = anchor["peptide_sequence"].upper()
        candidates = [
            {
                "chain_id": chain,
                "start": offset + anchor["site_start_in_peptide"],
                "end": offset + anchor["site_end_in_peptide"],
            }
            for chain, sequence in sorted(chains.items())
            for offset in range(len(sequence) - len(peptide) + 1)
            if sequence.startswith(peptide, offset)
        ]
    return coordinates(name, chains[name], first, last), candidates if len(candidates) > 1 else []


def site_localization_basis(provenance, site, candidates):
    """Classify fragment evidence after endpoint_site has checked its coordinates."""
    if not isinstance(provenance, dict):
        return None
    declared = provenance.get("site_localization_basis")
    if declared is not None and (declared != CANDIDATE_FRAGMENT_ASSIGNMENT or site is None):
        raise ValueError("provenance.site_localization_basis requires a candidate site")
    if site is None:
        return None
    if declared or provenance.get("localization") == "intact_fragment_mass_assignment":
        return CANDIDATE_FRAGMENT_ASSIGNMENT
    if candidates:
        return AMBIGUOUS_REPORTER_PEPTIDE
    if provenance.get("site_anchor") is not None:
        return "reporter_peptide"
    return None


def observed_interval(entry):
    interval = parse_uncertainty(entry.get("observation_bounds"))
    if interval is None:
        return None
    if entry.get("prediction") is not None:
        raise ValueError("Use a point observation or observation bounds")
    bounds = {}
    for side in ("lower", "upper"):
        value = interval.get(side)
        inclusive = interval.get(f"{side}_inclusive", value is not None)
        if type(inclusive) is not bool or (value is None and inclusive):
            raise ValueError(f"Invalid inclusivity for observation {side} bound")
        bounds[side] = value
        bounds[f"{side}_inclusive"] = inclusive
    if bounds["lower"] == bounds["upper"] and not (
        bounds["lower_inclusive"] and bounds["upper_inclusive"]
    ):
        raise ValueError("Observation bounds must describe a nonempty interval")
    return bounds


def measured_function_retention(row):
    return (
        row["axis"] == FUNCTION_AXIS
        and row["measurement_kind"] == "retained_fraction"
        and row["calibration_status"] == "measured"
    )


def retained_bounds(row, observed):
    if (
        observed is None
        or row["measurement_kind"] != "retained_fraction"
        or row["calibration_status"] != "measured"
    ):
        return None
    scale = RETENTION_SCALES.get(row["unit"])
    if scale is None:
        return None
    allow_above_reference = measured_function_retention(row)
    low, high = observed["lower"], observed["upper"]
    low = 0 if low is None else low
    if high is None:
        high = math.inf if allow_above_reference else scale
    low_closed = observed["lower"] is None or observed["lower_inclusive"]
    high_closed = observed["upper"] is None or observed["upper_inclusive"]
    if not 0 <= low <= high or (low == high and not (low_closed and high_closed)):
        return None
    if high > scale and not allow_above_reference:
        return None
    # Functional activity ratios can exceed the reference. All such values map to zero deficit.
    if low >= scale:
        return {"lower": 0.0, "upper": 0.0, "lower_inclusive": True, "upper_inclusive": True}
    return {
        "lower": (low / scale - 1) * 100,
        "upper": (min(high, scale) / scale - 1) * 100,
        "lower_inclusive": low_closed,
        "upper_inclusive": high > scale or high_closed,
    }


def score_evidence_status(row, site, matches, composition_ood):
    calibration = row["calibration_status"]
    provenance = row.get("provenance")
    has_measurement_source = isinstance(provenance, dict) and any(
        provenance.get(field) for field in ("source", "source_observation_id", "assay_id")
    )
    if calibration not in {"calibrated", "measured"}:
        return "requires_measurement_or_calibration"
    if calibration == "calibrated" and not row.get("model_id"):
        return "model_provenance_missing"
    if calibration == "measured" and not has_measurement_source:
        return "measurement_provenance_missing"
    if row["support_status"] != "supported":
        return "requires_supported_endpoint"
    if not matches:
        return "requires_matched_exposure"
    if composition_ood and calibration != "measured":
        return "composition_out_of_domain"
    if row["scope"] == "site" and site is None:
        return "site_coordinates_unverified"
    return "scored"


def reported_exposure(provenance):
    if not isinstance(provenance, dict) or provenance.get("exposure") is None:
        return {}
    exposure = provenance["exposure"]
    if not isinstance(exposure, dict):
        raise ValueError("provenance.exposure must be an object")
    return {key: value for key, value in exposure.items() if value is not None}


def measured_site_damage(entry, row, site, status, bounds, *, candidate=False):
    """Represent a measured excess in local damage in its native units."""
    result = {"negative_site_damage_pp": None, "negative_site_damage_pp_bounds": None}
    if candidate or entry.get("site_damage_delta") is not True:
        return result
    delta = row["prediction"]
    readings = [delta] if bounds is None else [bounds["lower"], bounds["upper"]]
    if (
        site is None
        or row["scope"] != "site"
        or row["unit"] != "percentage_points"
        or row["measurement_kind"] != "raw"
        or not any(value is not None for value in readings)
        or any(value is not None and not -100 <= value <= 100 for value in readings)
    ):
        raise ValueError(
            "site_damage_delta requires a localized damage increase in percentage points"
        )
    if row["calibration_status"] != "measured" or status != "raw_observation_only":
        return result
    if bounds is None:
        return {**result, "negative_site_damage_pp": min(0, -delta)}
    lower = -100 if bounds["lower"] is None else bounds["lower"]
    upper = 100 if bounds["upper"] is None else bounds["upper"]
    lower_closed = bounds["lower"] is None or bounds["lower_inclusive"]
    upper_closed = bounds["upper"] is None or bounds["upper_inclusive"]
    if lower == upper and not (lower_closed and upper_closed):
        return result
    return {
        **result,
        "negative_site_damage_pp_bounds": {
            "lower": min(0, -upper),
            "upper": min(0, -lower),
            "lower_inclusive": upper <= 0 or upper_closed,
            "upper_inclusive": lower < 0 or lower_closed,
        },
    }


def endpoint_rows(entries, chains, conditions, out_of_domain):
    rows = []
    condition_id = conditions.get("condition_id")
    known_chemistry = conditions.get("ph") is not None or conditions.get("naoh_m") is not None
    known_exposure = known_chemistry and all(
        conditions.get(field) is not None for field in ("temperature_c", "duration_h")
    )
    for entry in entries:
        site, candidates = endpoint_site(entry, chains)
        axes = build_scorecard([entry])
        row = axes[entry["axis"]][0]
        localization_basis = site_localization_basis(row.get("provenance"), site, candidates)
        candidate = localization_basis in UNRESOLVED_SITE_LOCALIZATION
        score = row["score"]
        scale = RETENTION_SCALES.get(row["unit"])
        if (
            score is None
            and measured_function_retention(row)
            and scale is not None
            and row["prediction"] is not None
            and row["prediction"] > scale
        ):
            score = {"value": 100, "kind": "retained_fraction"}
        bounds = observed_interval(entry)
        observation_text = entry.get("observation_text")
        if observation_text is not None:
            nonempty_text(observation_text, "observation_text")
        status = row["score_status"]
        signed_bounds = retained_bounds(row, bounds)
        exposure = reported_exposure(row.get("provenance"))
        measured_value = row["calibration_status"] == "measured" and row["prediction"] is not None
        if (
            score is not None
            or bounds is not None
            or observation_text is not None
            or measured_value
        ):
            matches = bool(
                condition_id
                and row.get("condition_id") == condition_id
                and known_exposure
                and all(
                    equal_condition_value(conditions.get(key), value)
                    for key, value in exposure.items()
                )
            )
            status = score_evidence_status(row, site, matches, out_of_domain)
        deficit = None
        score_kind = None
        if status == "scored":
            if candidate:
                status = "raw_observation_only"
            elif score is not None:
                deficit = min(0.0, score["value"] - 100)
                score_kind = score["kind"]
            elif signed_bounds is not None:
                status = "scored_interval"
                score_kind = "retained_fraction"
            else:
                status = "raw_observation_only"
        rows.append(
            {
                **{
                    key: row[key]
                    for key in (
                        "axis",
                        "endpoint_id",
                        "unit",
                        "reference",
                        "scope",
                        "measurement_kind",
                        "prediction",
                        "uncertainty",
                        "support_status",
                        "calibration_status",
                        "evidence_tier",
                    )
                },
                "endpoint_provenance": row.get("provenance"),
                "endpoint_condition_id": row.get("condition_id"),
                "model_id": row.get("model_id"),
                "site": site,
                **({"site_localization_basis": localization_basis} if localization_basis else {}),
                **({"candidate_sites": candidates} if candidates else {}),
                "score_kind": score_kind,
                "negative_score": deficit,
                "negative_score_bounds": signed_bounds if status == "scored_interval" else None,
                **measured_site_damage(entry, row, site, status, bounds, candidate=candidate),
                "observation_bounds": bounds,
                "observation_text": observation_text,
                "status": status,
            }
        )
    return rows


def unique_scored_components(rows, axes):
    selected = {}
    unresolved = {}
    for axis in axes:
        eligible = [
            row
            for row in rows
            if row["axis"] == axis
            and row["score_kind"] is not None
            and row["scope"] != "site"
            and row["site"] is None
        ]
        if len(eligible) == 1:
            selected[axis] = eligible[0]
        else:
            unresolved[axis] = "ambiguous_scored_endpoints" if eligible else "no_scored_endpoint"
    return selected, unresolved


def recovery_context(metadata):
    """Return source-declared measurement state and post-exposure handling."""
    context = {
        key: metadata[key]
        for key in ("measurement_state", "recovery_protocol")
        if metadata.get(key) is not None
    }
    readout = metadata.get("readout_protocol")
    if isinstance(readout, dict):
        for field, value in readout.items():
            if value is None or not (
                field == "measurement_state"
                or any(part in field for part in ("recovery", "neutral", "storage"))
            ):
                continue
            if not equal_condition_value(context.setdefault(field, value), value):
                raise ValueError(f"Conflicting measurement recovery field: {field}")
    return context


def measurement_context_issue(provenance, *, require_link):
    compatible = all(
        equal_condition_value(item.get(field), provenance[0].get(field))
        for field in SOURCE_CONTEXT_FIELDS
        for item in provenance[1:]
    )
    if not compatible:
        return "mixed_source_context"
    recovery = [recovery_context(item) for item in provenance]
    if any(not equal_condition_value(context, recovery[0]) for context in recovery[1:]):
        return "mixed_recovery_context"
    if (
        require_link
        and len(provenance) > 1
        and not any(
            provenance[0].get(key)
            and all(
                equal_condition_value(row.get(key), provenance[0][key]) for row in provenance[1:]
            )
            for key in ("run_id", "sample_id", "source_batch_id", "source_observation_id")
        )
    ):
        return "unlinked_measurement_context"
    return None


def comparison_issue(selected):
    if len({row["score_kind"] for row in selected.values()}) != 1:
        return "mixed_score_semantics"
    if len({row["reference"] for row in selected.values()}) != 1:
        return "mixed_reference"
    provenance = [
        source if isinstance(source, dict) else {}
        for source in (row["endpoint_provenance"] for row in selected.values())
    ]
    context_issue = measurement_context_issue(
        provenance,
        require_link=all(row["calibration_status"] == "measured" for row in selected.values()),
    )
    if context_issue:
        return context_issue
    exposures = {}
    for row in selected.values():
        for field, value in reported_exposure(row["endpoint_provenance"]).items():
            if not equal_condition_value(exposures.setdefault(field, value), value):
                return "incomparable_conditions"
    return None


def weighted_bounds(selected, weights, total_weight, unresolved_weight=0.0):
    bounds = {}
    for side, unknown_score in (("lower", -100), ("upper", 0)):
        closed = f"{side}_inclusive"
        contributions = [unknown_score * unresolved_weight]
        bounds[closed] = True
        for axis, row in selected.items():
            interval = row["negative_score_bounds"]
            value = row["negative_score"] if interval is None else interval[side]
            contributions.append(value * weights[axis])
            if interval is not None:
                bounds[closed] &= interval[closed]
        bounds[side] = min(0, max(-100, math.fsum(contributions) / total_weight))
    return bounds


def partial_score_bounds(selected, unresolved, weights, total_weight):
    """Bound the configured index conditional on the available measured scores."""
    measured = {
        axis: row for axis, row in selected.items() if row["calibration_status"] == "measured"
    }
    if not measured or comparison_issue(measured):
        return None
    unresolved = {
        **unresolved,
        **{axis: "no_measured_score" for axis in selected if axis not in measured},
    }
    unknown_weight = math.fsum(weights[axis] for axis in unresolved)
    return {
        **weighted_bounds(measured, weights, total_weight, unknown_weight),
        "known_weight_fraction": math.fsum(weights[axis] for axis in measured) / total_weight,
        "score_kind": next(iter(measured.values()))["score_kind"],
        "components": {axis: row["endpoint_id"] for axis, row in measured.items()},
        "unresolved_axes": unresolved,
    }


def signed_index(rows, axes, weights):
    selected, unresolved = unique_scored_components(rows, axes)
    total_weight = math.fsum(weights[axis] for axis in axes)
    if unresolved:
        result = {"negative_score": None, "status": "missing_or_ambiguous_components"}
        bounds = partial_score_bounds(selected, unresolved, weights, total_weight)
        if bounds is not None:
            result["partial_score_bounds"] = bounds
        return result
    status = comparison_issue(selected)
    if status:
        return {"negative_score": None, "status": status}
    output = {
        "negative_score": None,
        "negative_score_bounds": None,
        "status": "scored",
        "score_kind": next(iter(selected.values()))["score_kind"],
        "components": {axis: row["endpoint_id"] for axis, row in selected.items()},
        "uncertainty": None,
    }
    if all(row["negative_score_bounds"] is None for row in selected.values()):
        output["negative_score"] = sum(
            row["negative_score"] * weights[axis] / total_weight for axis, row in selected.items()
        )
        return output
    return {
        **output,
        "status": "scored_interval",
        "negative_score_bounds": weighted_bounds(selected, weights, total_weight),
    }


def site_annotation_evidence(row):
    if row.get("site_localization_basis") == CANDIDATE_FRAGMENT_ASSIGNMENT:
        return "Candidate bond from fragment assignment"
    if row.get("site_localization_basis") == AMBIGUOUS_REPORTER_PEPTIDE:
        return "Candidate coordinates from a nonunique reporter peptide"
    if row["calibration_status"] == "measured" and row["status"] in {
        "scored",
        "scored_interval",
        "raw_observation_only",
    }:
        return "Mapped measured endpoint"
    return "Localized endpoint and sequence mapping"


def build_risk_report(case):
    """Build a signed risk report for one construct, keeping review windows separate."""
    case_id = nonempty_text(case.get("case_id"), "case_id")
    chains = sequence_chains(case)
    conditions = read_conditions(case)
    entries = case.get("endpoints", [])
    if not isinstance(entries, list) or not all(isinstance(row, dict) for row in entries):
        raise ValueError("endpoints must be a list of objects")
    if not chains and any(
        row.get("calibration_status") != "measured" or row.get("measurement_kind", "raw") != "raw"
        for row in entries
    ):
        raise ValueError("Unsequenced material supports raw measured endpoints")
    checks = composition_checks(chains)
    composition_ood = any(row["composition_flags"] for row in checks)
    sequence_support = "not_assessed"
    if not chains:
        sequence_support = "sequence_unavailable"
    elif composition_ood:
        sequence_support = "composition_out_of_domain"
    evidence = endpoint_rows(entries, chains, conditions, composition_ood)
    priorities = review_sequences(chains, conditions)
    physicochemical = {}
    if "physchem" in case:
        exposure, termini = evidence_conditions_and_termini(case, chains)
        physicochemical["physchem"] = build_physchem_report(
            {**case, "conditions": exposure}, chains, chain_copy_numbers(case), termini, priorities
        )
    weights = weights_for(case.get("weights", DEFAULT_WEIGHTS), AXES)
    endpoint_annotations = [
        {
            **row["site"],
            "mechanism_or_axis": row["endpoint_id"],
            "negative_score": row["negative_score"],
            "negative_site_damage_pp": row["negative_site_damage_pp"],
            "negative_site_damage_pp_bounds": row["negative_site_damage_pp_bounds"],
            "negative_score_bounds": row["negative_score_bounds"],
            "observation_bounds": row["observation_bounds"],
            "observation_text": row["observation_text"],
            "endpoint_id": row["endpoint_id"],
            "endpoint_condition_id": row["endpoint_condition_id"],
            "review_priority": None,
            "status": row["status"],
            "evidence": site_annotation_evidence(row),
            "native_value": row["prediction"],
            "native_unit": row["unit"],
            "reference": row["reference"],
            "calibration_status": row["calibration_status"],
            "scope": row["scope"],
            "measurement_kind": row["measurement_kind"],
            **tabular_provenance(row),
            **({"candidate_sites": row["candidate_sites"]} if "candidate_sites" in row else {}),
            "sources": [row["endpoint_provenance"]["source"]]
            if isinstance(row["endpoint_provenance"], dict)
            and row["endpoint_provenance"].get("source")
            else [],
        }
        for row in evidence
        if row["site"] is not None
    ]
    return {
        "schema_version": 2,
        "case_id": case_id,
        **{
            field: nonempty_text(case[field], field)
            for field in ("construct_id", "construct_name", "sequence_match_scope")
            if case.get(field) is not None
        },
        "conditions": conditions,
        "sequence_support": sequence_support,
        "composition": checks,
        "score_definition": "0 = complete retention or success, -100 = complete loss or failure",
        "observation_bounds_definition": (
            "Native measurement ranges and detection limits, with explicit endpoint inclusivity. "
            "Signed ranges preserve those bounds for matched, measured retention."
        ),
        "site_damage_definition": (
            "A local penalty in percentage points for measured damage above the stated control. "
            "Zero indicates no observed excess in that comparison."
        ),
        "review_priority_definition": "Ordinal sequence review order. Review -2 before -1.",
        "weighting": {
            "policy": "user_specified" if "weights" in case else "alkali_risk_default_v1",
            "weights": weights,
            "basis": "Decision weights only. Default is 0.60 physicochemical / 0.40 function. "
            "Physicochemical is 0.60 physical / 0.40 chemical, "
            "with physical split 0.40 shape / 0.40 chain / 0.20 assembly.",
        },
        "indices": {
            "physicochemical": signed_index(evidence, PHYSICOCHEMICAL, weights),
            "function": signed_index(evidence, (FUNCTION_AXIS,), weights),
            "total": signed_index(evidence, AXES, weights)
            if case.get("include_total") is True
            else {"negative_score": None, "status": "total_not_requested"},
        },
        "endpoints": evidence,
        **physicochemical,
        "sequence_annotations": sorted(
            [*priorities, *endpoint_annotations],
            key=lambda row: (row["chain_id"], row["start"], row["end"], row["mechanism_or_axis"]),
        ),
    }


def tabular_bounds(row):
    native = row.get("observation_bounds") or {}
    signed = row.get("negative_score_bounds") or {}
    site = row.get("negative_site_damage_pp_bounds") or {}
    return {
        **{f"native_observation_{key}": value for key, value in native.items()},
        **{f"negative_score_{key}": value for key, value in signed.items()},
        **{f"negative_site_damage_pp_{key}": value for key, value in site.items()},
    }


def tabular_partial_score(row):
    partial = row.get("partial_score_bounds")
    if partial is None:
        return {}
    return {
        **{
            f"partial_score_{key}": partial[key]
            for key in (
                "lower",
                "upper",
                "lower_inclusive",
                "upper_inclusive",
                "known_weight_fraction",
            )
        },
        "partial_score_components_json": json.dumps(partial["components"], sort_keys=True),
        "partial_score_unresolved_axes_json": json.dumps(
            partial["unresolved_axes"], sort_keys=True
        ),
    }


def tabular_provenance(row):
    provenance = row["endpoint_provenance"]
    if not isinstance(provenance, dict):
        return {}
    fields = {
        key: provenance.get(key) for key in ("source_locator", "assay_protocol", "localization")
    }
    if "source_observation_id" in provenance:
        fields["source_observation_id"] = provenance["source_observation_id"]
    if "site_localization_basis" in row:
        fields["site_localization_basis"] = row["site_localization_basis"]
    if context := recovery_context(provenance):
        fields["recovery_context_json"] = json.dumps(context, sort_keys=True)
    return fields


def condition_values(conditions):
    values = {
        key: value
        for key, value in conditions.items()
        if key != "condition_id" and value is not None
    }
    concentration = values.pop("buffer_concentration_molar", None)
    if concentration is not None:
        canonical = values.setdefault("buffer_molar", concentration)
        if not equal_condition_value(canonical, concentration):
            raise ValueError("Conflicting exposure buffer concentrations")
    return values


def equal_condition_value(left, right):
    if isinstance(left, dict) and isinstance(right, dict):
        return left.keys() == right.keys() and all(
            equal_condition_value(value, right[key]) for key, value in left.items()
        )
    if isinstance(left, list) and isinstance(right, list):
        return len(left) == len(right) and all(
            equal_condition_value(a, b) for a, b in zip(left, right, strict=True)
        )
    if type(left) in (int, float) and type(right) in (int, float):
        return left == right
    return type(left) is type(right) and left == right


def reference_chain_mapping(source, query):
    if (
        not source
        or not query
        or not all(set(sequence) <= CANONICAL for sequence in query.values())
    ):
        return None
    if source == query:
        return {name: name for name in source}
    query_by_sequence = {sequence: name for name, sequence in query.items()}
    # Equally named, identical chains are literal matches above. Renaming chains
    # with repeated sequences cannot establish a unique site correspondence.
    if len(query_by_sequence) != len(query) or set(source.values()) != query_by_sequence.keys():
        return None
    if len(source) != len(query):
        return None
    return {name: query_by_sequence[sequence] for name, sequence in source.items()}


def chain_copy_numbers(case):
    copies = {}
    for position, chain in enumerate(case.get("chains") or [], 1):
        count = chain.get("copy")
        if count is not None:
            if type(count) is not int or count <= 0:
                raise ValueError("Chain copy must be a positive integer")
            copies[chain.get("chain_id", str(position))] = count
    return copies


def chain_copies_match(mapping, source_copies, query_copies):
    return all(
        query_id not in query_copies or source_copies.get(source_id) == query_copies[query_id]
        for source_id, query_id in mapping.items()
    )


def normalize_terminal_form(value):
    term = " ".join(nonempty_text(value, "chain terminus").casefold().split())
    return TERMINI_ALIASES.get(term, term)


def chain_termini(case):
    terminals = {}
    for position, chain in enumerate(case.get("chains") or [], 1):
        termini = chain.get("termini")
        if termini is None:
            continue
        if not isinstance(termini, dict) or termini.keys() - {"n", "c"}:
            raise ValueError("Chain termini must be an object with n and/or c fields")
        terminals[chain.get("chain_id", str(position))] = {
            end: normalize_terminal_form(value) for end, value in termini.items()
        }
    return terminals


def evidence_conditions_and_termini(case, chains):
    conditions = condition_values(read_conditions(case))
    terminals = chain_termini(case)
    if len(chains) != 1:
        return conditions, terminals
    # The older source format records ends of single-chain peptides in conditions.
    legacy = {}
    combined = conditions.get("terminal_chemistry")
    if isinstance(combined, str) and combined.strip().casefold() == "n-acetyl and c-amidated":
        legacy = {"n": "acetyl", "c": "amide"}
        del conditions["terminal_chemistry"]
    for end in ("n", "c"):
        value = conditions.pop(f"{end}_terminus", None)
        if value is not None:
            normalized = normalize_terminal_form(value)
            if legacy.setdefault(end, normalized) != normalized:
                raise ValueError("Conflicting terminal chemistry in conditions")
    if legacy:
        declared = terminals.setdefault(next(iter(chains)), {})
        for end, value in legacy.items():
            if declared.setdefault(end, value) != value:
                raise ValueError("Conflicting chain and condition terminal chemistry")
    return conditions, terminals


def terminal_match_status(mapping, source_termini, query_termini):
    complete = True
    for source_id, query_id in mapping.items():
        known = source_termini.get(source_id, {})
        stated = query_termini.get(query_id, {})
        if any(known.get(end) != value for end, value in stated.items()):
            return "chain_terminal_chemistry_not_matched"
        complete &= known.keys() <= stated.keys()
    return "matched" if complete else UNCONFIRMED_TERMINI


def evidence_references(library):
    if not isinstance(library, list):
        raise ValueError("The evidence library must be a list of source cases")
    seen = set()
    references = []
    for case in library:
        case_id = nonempty_text(case.get("case_id"), "evidence library case_id")
        if case_id in seen:
            raise ValueError(f"Duplicate evidence library case ID: {case_id}")
        seen.add(case_id)
        measured = [
            item
            for item in case.get("endpoints", [])
            if item.get("calibration_status") == "measured"
            and (item.get("provenance") or {}).get("source")
        ]
        if measured:
            chains = sequence_chains(case)
            if chains:
                references.append(
                    (chains, chain_copy_numbers(case), {**case, "endpoints": measured})
                )
    return references


def evidence_lookup(case, references):
    """Return source reports alongside the query without transferring their scores."""
    query = sequence_chains(case)
    if not query:
        return {
            "status": "sequence_unavailable",
            "matching_source_reports": [],
            "available_source_contexts": [],
        }
    query_copies = chain_copy_numbers(case)
    stated, query_termini = evidence_conditions_and_termini(case, query)
    selected = case.get("evidence_case_id")
    if selected is not None:
        nonempty_text(selected, "evidence_case_id")
    contexts, matches = [], []
    chain_copy_mismatch = False
    terminal_mismatch = False
    for source_chains, source_copies, original in references:
        if selected is not None and selected != original["case_id"]:
            continue
        if case.get("construct_id") is not None and case["construct_id"] != original.get(
            "construct_id"
        ):
            continue
        mapping = reference_chain_mapping(source_chains, query)
        if mapping is None:
            continue
        if not chain_copies_match(mapping, source_copies, query_copies):
            chain_copy_mismatch = True
            continue
        conditions = read_conditions(original)
        known, source_termini = evidence_conditions_and_termini(original, source_chains)
        terminal_status = terminal_match_status(mapping, source_termini, query_termini)
        if terminal_status not in {"matched", UNCONFIRMED_TERMINI}:
            terminal_mismatch = True
            continue
        context = {
            "evidence_case_id": original["case_id"],
            "construct_id": original.get("construct_id"),
            "construct_name": original.get("construct_name"),
            "source_chain_to_query_chain": mapping,
            **({"source_chain_copy_numbers": source_copies} if source_copies else {}),
            **(
                {
                    "source_chain_termini": source_termini,
                    "terminal_chemistry_status": terminal_status,
                }
                if source_termini
                else {}
            ),
            "source_conditions": conditions,
            **(
                {"sequence_match_scope": original["sequence_match_scope"]}
                if "sequence_match_scope" in original
                else {}
            ),
        }
        contexts.append(context)
        compatible = all(
            key in known and equal_condition_value(known[key], value)
            for key, value in stated.items()
        )
        complete = all(key in known for key in ("temperature_c", "duration_h")) and (
            "naoh_m" in known or ("ph" in known and bool(known.get("buffer")))
        )
        if compatible and (
            selected is not None
            or (terminal_status == "matched" and complete and known.keys() == stated.keys())
        ):
            matches.append({**context, "source_report": build_risk_report(original)})
    if matches:
        status = "source_case_selected" if selected is not None else "matching_reported_conditions"
    elif contexts:
        status = "conditions_not_matched"
    elif terminal_mismatch:
        status = "chain_terminal_chemistry_not_matched"
    elif chain_copy_mismatch:
        status = "chain_copy_number_not_matched"
    else:
        status = "sequence_or_source_case_not_found"
    return {
        "status": status,
        "matching_source_reports": matches,
        "available_source_contexts": contexts,
    }


def write_table(reports, output):
    with output.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=TABLE_FIELDS, delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        for report in reports:
            base = {
                "case_id": report["case_id"],
                "construct_id": report.get("construct_id"),
                "construct_name": report.get("construct_name"),
                "sequence_match_scope": report.get("sequence_match_scope"),
                **{
                    key: report["conditions"].get(key)
                    for key in (
                        "condition_id",
                        "ph",
                        "naoh_m",
                        "temperature_c",
                        "duration_h",
                        "alkali",
                    )
                },
            }
            for name, row in report["indices"].items():
                writer.writerow(
                    {
                        **base,
                        "section": "construct_index",
                        "mechanism_or_axis": name,
                        "negative_score": row["negative_score"],
                        "status": row["status"],
                        **tabular_bounds(row),
                        **tabular_partial_score(row),
                    }
                )
            for row in report["endpoints"]:
                interval = row["uncertainty"] or {}
                provenance = row["endpoint_provenance"] or {}
                writer.writerow(
                    {
                        **base,
                        "section": "endpoint",
                        "mechanism_or_axis": row["axis"],
                        **(row["site"] or {}),
                        "endpoint_id": row["endpoint_id"],
                        "endpoint_condition_id": row["endpoint_condition_id"],
                        "scope": row["scope"],
                        "measurement_kind": row["measurement_kind"],
                        "negative_score": row["negative_score"],
                        "negative_site_damage_pp": row["negative_site_damage_pp"],
                        "observation_text": row["observation_text"],
                        **tabular_bounds(row),
                        **tabular_provenance(row),
                        "candidate_sites_json": json.dumps(row["candidate_sites"])
                        if "candidate_sites" in row
                        else "",
                        "status": row["status"],
                        "calibration_status": row["calibration_status"],
                        "evidence": row["evidence_tier"],
                        "native_unit": row["unit"],
                        "native_value": row["prediction"],
                        "reference": row["reference"],
                        "native_uncertainty_lower": interval.get("lower"),
                        "native_uncertainty_upper": interval.get("upper"),
                        "source": provenance.get("source", "")
                        if isinstance(provenance, dict)
                        else "",
                    }
                )
            for row in report["sequence_annotations"]:
                values = {key: row[key] for key in TABLE_FIELDS if key in row}
                writer.writerow(
                    {
                        **base,
                        **values,
                        **tabular_bounds(row),
                        "candidate_sites_json": json.dumps(row["candidate_sites"])
                        if "candidate_sites" in row
                        else "",
                        "section": "sequence_region",
                        "source": " | ".join(row["sources"]),
                    }
                )
            if "physchem" in report:
                for row in physchem_table_rows(report["physchem"]):
                    writer.writerow({**base, **row})


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cases", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--tsv", type=Path)
    source = parser.add_mutually_exclusive_group()
    source.add_argument("--evidence-library", type=Path)
    source.add_argument(
        "--evidence-catalog", type=Path, help="Local SQLite public reference catalog"
    )
    args = parser.parse_args()
    paths = [
        path
        for path in (
            args.cases,
            args.output,
            args.tsv,
            args.evidence_library,
            args.evidence_catalog,
        )
        if path
    ]
    if len({path.resolve() for path in paths}) != len(paths):
        parser.error("Use separate paths for query input, evidence library and score outputs")
    cases = json.loads(args.cases.read_text(encoding="utf-8"))
    if not isinstance(cases, list):
        cases = [cases]
    cases, structure_inputs = resolve_structure_paths(cases, args.cases.resolve().parent)
    if any(path.resolve() in structure_inputs for path in (args.output, args.tsv) if path):
        parser.error("Use score output paths separate from coordinate inputs")
    reports = [build_risk_report(case) for case in cases]
    if len({report["case_id"] for report in reports}) != len(reports):
        parser.error("Case IDs must be unique")
    matched_reports = {}
    library, fingerprint = None, None
    if args.evidence_library:
        library = json.loads(args.evidence_library.read_text(encoding="utf-8"))
    if args.evidence_catalog:
        library, fingerprint, inputs = load_reference_catalog(args.evidence_catalog)
        if output_overlaps_inputs(
            [path for path in (args.output, args.tsv) if path], inputs | {args.cases.resolve()}
        ):
            parser.error(
                "Use score output paths separate from the catalog and its registered inputs"
            )
    if library is not None:
        references = evidence_references(library)
        for case, report in zip(cases, reports, strict=True):
            lookup = evidence_lookup(case, references)
            if fingerprint is not None:
                lookup["reference_catalog_payload_sha256"] = fingerprint
            report["evidence_lookup"] = lookup
            for match in lookup["matching_source_reports"]:
                source_id = f"evidence:{match['evidence_case_id']}"
                matched_reports[source_id] = {**match["source_report"], "case_id": source_id}
    if args.tsv and matched_reports.keys() & {report["case_id"] for report in reports}:
        parser.error("Query IDs must differ from the matched evidence IDs prefixed with evidence:")
    args.output.parent.mkdir(parents=True, exist_ok=True)
    rendered = json.dumps(reports, ensure_ascii=False, indent=2, allow_nan=False)
    args.output.write_text(rendered + "\n", encoding="utf-8")
    if args.tsv:
        args.tsv.parent.mkdir(parents=True, exist_ok=True)
        write_table([*reports, *matched_reports.values()], args.tsv)


if __name__ == "__main__":
    main()
