"""Replay explicitly scoped irreversible first-order rates without fitting a model."""

import math
import re
from collections import defaultdict
from hashlib import sha256
from sys import float_info
from urllib.parse import urlparse

CANONICAL = frozenset("ACDEFGHIKLMNPQRSTVWY")
KINETIC_MODEL = "irreversible_first_order"
REFERENCE = "same_construct_initially_unchanged"
SIGNAL_REFERENCE = "same_construct_fitted_initial_parent_signal"
SIGNAL_QUANTITY = "normalized_unmodified_site_signal_proxy"
QUANTITY = {
    "chemical_site": "unmodified_site_molar_fraction",
    "scissile_bond": "intact_bond_molar_fraction",
    "unchanged_construct": "recovered_chemically_unchanged_construct_amount",
    "intact_construct": "recovered_full_length_construct_amount",
}
LOCAL_ENDPOINTS = {"chemical_site", "scissile_bond"}
READOUT_FIELDS = {"measurement_state", "recovery_protocol"}
NON_EXPOSURE_FIELDS = READOUT_FIELDS | {
    "c_terminus",
    "condition_id",
    "duration_h",
    "molecular_form",
    "n_terminus",
    "readout_protocol",
    "terminal_chemistry",
}
UNKNOWN = {"unknown", "unspecified", "unreported", "not reported", "not available", "n/a"}
REFERENCE_SCOPES = ("reference_only", "unsequenced_material")


def known_text(value):
    if not isinstance(value, str):
        return False
    normalized = " ".join(value.casefold().replace("_", " ").split())
    return bool(normalized) and normalized not in UNKNOWN


def same_value(left, right):
    if isinstance(left, dict) and isinstance(right, dict):
        return left.keys() == right.keys() and all(
            same_value(value, right[key]) for key, value in left.items()
        )
    if isinstance(left, list) and isinstance(right, list):
        return len(left) == len(right) and all(
            same_value(a, b) for a, b in zip(left, right, strict=True)
        )
    if type(left) in (float, int) and type(right) in (float, int):
        return left == right
    return type(left) is type(right) and left == right


def numeric(value):
    if type(value) not in (float, int):
        return False
    try:
        return math.isfinite(value)
    except OverflowError:
        return False


def known_context(value):
    if isinstance(value, dict):
        return all(known_text(key) and known_context(item) for key, item in value.items())
    if isinstance(value, list):
        return all(known_context(item) for item in value)
    return type(value) is bool or numeric(value) or known_text(value)


def has_context_value(value):
    if isinstance(value, dict):
        return any(has_context_value(item) for item in value.values())
    if isinstance(value, list):
        return any(has_context_value(item) for item in value)
    return True


def closed_nonnegative_interval(values, field):
    if (
        not isinstance(values, list)
        or len(values) != 2
        or not all(numeric(value) for value in values)
        or not 0 <= values[0] <= values[1]
    ):
        raise ValueError(f"{field} must contain two finite, ordered, nonnegative values")
    return values


def normalized_exposure(values):
    exposure = {
        key: value
        for key, value in values.items()
        if value is not None and key not in NON_EXPOSURE_FIELDS
    }
    concentration = exposure.pop("buffer_concentration_molar", None)
    if concentration is not None and not same_value(
        exposure.setdefault("buffer_molar", concentration), concentration
    ):
        raise ValueError("Conflicting exposure buffer concentrations")
    return exposure


def complete_exposure(exposure):
    return (
        numeric(exposure.get("ph"))
        and numeric(exposure.get("temperature_c"))
        and exposure["temperature_c"] > -273.15
        and known_text(exposure.get("buffer"))
        and known_context(exposure)
        and all(
            numeric(exposure[key]) and exposure[key] >= 0
            for key in ("buffer_molar", "naoh_m", "ionic_strength_molar")
            if key in exposure
        )
    )


def complete_readout(readout):
    state = readout.get("measurement_state")
    recovery = readout.get("recovery_protocol")
    return (
        known_text(state)
        and not any(word in UNKNOWN for word in state.lower().replace("_", " ").split())
        and isinstance(recovery, dict)
        and known_context(recovery)
        and (not recovery if state == "during_exposure" else has_context_value(recovery))
    )


def consistent_field(field, contexts):
    values = [
        context[field] for context in contexts if field in context and context[field] is not None
    ]
    if not values:
        return None
    if any(not same_value(values[0], value) for value in values[1:]):
        raise ValueError(f"Conflicting kinetics field {field}")
    return values[0]


def readout_context(*contexts):
    nested = [context.get("readout_protocol") for context in contexts]
    explicit = (*contexts, *(protocol for protocol in nested if isinstance(protocol, dict)))
    return {field: consistent_field(field, explicit) for field in sorted(READOUT_FIELDS)}


def construct_signature(chains, construct_id, form, copies, termini):
    if (
        not known_text(construct_id)
        or not known_text(form)
        or not chains
        or set(chains) != set(copies)
        or set(chains) != set(termini)
    ):
        return None
    result = {}
    for name, sequence in chains.items():
        ends = termini[name]
        if (
            not sequence
            or not set(sequence) <= CANONICAL
            or type(copies[name]) is not int
            or copies[name] < 1
            or set(ends) != {"n", "c"}
            or not all(known_text(end) for end in ends.values())
        ):
            return None
        result[name] = {
            "sequence_sha256": sha256(sequence.encode("ascii")).hexdigest(),
            "copy": copies[name],
            "termini": ends,
        }
    return {"construct_id": construct_id, "molecular_form": form, "chains": result}


def validate_scope(record, rate_id):
    endpoint = record.get("endpoint")
    evidence = record.get("source")
    if (
        not isinstance(endpoint, str)
        or endpoint not in QUANTITY
        or not known_text(record.get("reaction"))
    ):
        raise ValueError(f"{rate_id}: expected a registered endpoint and named reaction")
    signal = record["reference"] == SIGNAL_REFERENCE
    if signal and endpoint != "chemical_site":
        raise ValueError(f"{rate_id}: fitted parent signal supports chemical_site only")
    quantity = SIGNAL_QUANTITY if signal else QUANTITY[endpoint]
    if (
        not isinstance(evidence, dict)
        or not known_text(evidence.get("url"))
        or not known_text(evidence.get("locator"))
        or evidence.get("quantity") != quantity
    ):
        raise ValueError(f"{rate_id}: expected a source, locator and matching measured quantity")
    url = urlparse(evidence["url"])
    if url.scheme not in {"http", "https"} or not url.hostname:
        raise ValueError(f"{rate_id}: source.url must be an HTTP(S) attribution")
    construct = record.get("construct")
    if not isinstance(construct, dict):
        raise ValueError(f"{rate_id}: expected a construct signature")
    chains = construct.get("chains")
    if not (
        known_text(construct.get("construct_id"))
        and known_text(construct.get("molecular_form"))
        and isinstance(chains, dict)
        and chains
        and all(
            known_text(key)
            and isinstance(value, dict)
            and isinstance(value.get("sequence_sha256"), str)
            and re.fullmatch(r"[a-f0-9]{64}", value["sequence_sha256"])
            and type(value.get("copy")) is int
            and value["copy"] > 0
            and isinstance(value.get("termini"), dict)
            and set(value["termini"]) == {"n", "c"}
            and all(known_text(end) for end in value["termini"].values())
            for key, value in chains.items()
        )
    ):
        raise ValueError(f"{rate_id}: incomplete chain, termini, copy or molecular-form identity")
    exposure = record.get("exposure")
    if not isinstance(exposure, dict) or exposure.keys() & NON_EXPOSURE_FIELDS:
        raise ValueError(f"{rate_id}: exposure must hold fixed conditions only")
    exposure = normalized_exposure(exposure)
    readout = readout_context(record)
    if not complete_exposure(exposure) or not complete_readout(readout):
        raise ValueError(f"{rate_id}: expected explicit exposure and recovery/readout metadata")
    if record.get("population_id") is not None and not known_text(record["population_id"]):
        raise ValueError(f"{rate_id}: population_id must name a measured population")
    return exposure, readout


def validate_site(record, chains):
    site = record.get("site")
    endpoint = record["endpoint"]
    if endpoint not in LOCAL_ENDPOINTS:
        if site is not None:
            raise ValueError(
                f"{record['rate_id']}: whole-construct rate cannot have a localized site"
            )
        return None
    if not isinstance(site, dict):
        raise ValueError(f"{record['rate_id']}: local rate requires a site object")
    chain, start, end = (site.get(key) for key in ("chain_id", "start", "end"))
    sequence = chains.get(chain) if isinstance(chain, str) else None
    width = 2 if endpoint == "scissile_bond" else 1
    if (
        sequence is None
        or type(start) is not int
        or type(end) is not int
        or not 1 <= start <= end <= len(sequence)
        or end - start + 1 != width
        or site.get("sequence") != sequence[start - 1 : end]
    ):
        raise ValueError(
            f"{record['rate_id']}: local rate site must match exact 1-based chain coordinates"
        )
    return {"chain_id": chain, "start": start, "end": end, "sequence": site["sequence"]}


def read_rate(record):
    point = record.get("rate_per_h")
    bounds = record.get("rate_bounds_per_h")
    if point is not None:
        if bounds is not None or not numeric(point) or point < 0:
            raise ValueError("Supply a nonnegative point rate or a rate interval per hour")
        return point, [point, point]
    return None, closed_nonnegative_interval(bounds, "rate_bounds_per_h")


def dose_bound(rate, duration, *, upper):
    if rate == 0 or duration == 0:
        return 0.0
    toward = math.inf if upper else 0.0
    rate_value, time_value = float(rate), float(duration)
    if rate_value < rate if upper else rate_value > rate:
        rate_value = math.nextafter(rate_value, toward)
    if time_value < duration if upper else time_value > duration:
        time_value = math.nextafter(time_value, toward)
    return math.nextafter(rate_value * time_value, toward)


def decay_bounds(rates, duration):
    # Bracket the exponent and fractions in their native units. In particular,
    # underflow to 0 is not an exact upper bound for a positive exponential.
    low_dose = dose_bound(rates[0], duration, upper=False)
    high_dose = dose_bound(rates[1], duration, upper=True)
    if high_dose == 0:
        return {"lower": 1.0, "upper": 1.0}, {"lower": 0.0, "upper": 0.0}
    retained = {
        "lower": math.nextafter(math.exp(-high_dose), 0.0),
        "upper": math.nextafter(math.exp(-low_dose), 1.0),
    }
    events = {
        "lower": math.nextafter(-math.expm1(-low_dose), 0.0),
        "upper": math.nextafter(-math.expm1(-high_dose), 1.0),
    }
    return retained, events


def point_score(rate, duration):
    x, y = float(rate), float(duration)
    dose = x * y
    if dose < float_info.min:
        # Scale before multiplying to preserve a representable tiny deficit.
        return -(100.0 * min(x, y)) * max(x, y)
    return 100.0 * math.expm1(-dose)


def calculate(record, site, point, interval, duration):
    bounds, events = decay_bounds(interval, duration)
    remaining = math.exp(-float(point) * float(duration)) if point is not None else None
    result = {
        "rate_id": record["rate_id"],
        "endpoint": record["endpoint"],
        "reaction": record["reaction"],
        "site": site,
        "model": KINETIC_MODEL,
        "reference": record["reference"],
        "source": record["source"],
        "population_id": record.get("population_id"),
        "fit_time_range_h": record["time_range_h"],
        "rate_per_h": point,
        "rate_bounds_per_h": interval if point is None else None,
    }
    if record["reference"] == SIGNAL_REFERENCE:
        return {
            **result,
            "signal_fraction": remaining,
            "signal_fraction_bounds": bounds if point is None else None,
            "retained_fraction": None,
            "retained_fraction_bounds": None,
            "event_probability_bounds": None,
            "negative_score": None,
            "negative_score_bounds": None,
            "status": "conditioned_parent_signal_estimate",
        }
    score = {
        "lower": math.nextafter(-100 * events["upper"], -100.0),
        "upper": math.nextafter(-100 * events["lower"], 0.0),
    }
    if events["upper"] == 0:
        score["lower"] = 0.0
    return {
        **result,
        "retained_fraction": remaining,
        "retained_fraction_bounds": bounds if point is None else None,
        "event_probability_bounds": events,
        "negative_score": point_score(point, duration) if point is not None else None,
        "negative_score_bounds": score if point is None else None,
        "status": "conditioned_kinetic_estimate",
    }


def item_rates(item):
    point = item["rate_per_h"]
    return item["rate_bounds_per_h"] if point is None else [point, point]


def joint_bounds(matched, duration):
    groups = defaultdict(list)
    for item in matched:
        if item["site"] and item["population_id"] and item["event_probability_bounds"] is not None:
            key = (
                item["site"]["chain_id"],
                item["endpoint"],
                item["source"]["url"],
                item["population_id"],
            )
            groups[key].append(item)
    result = []
    for (chain, endpoint, source, population), items in sorted(groups.items()):
        if len(items) < 2:
            continue
        entry = {
            "chain_id": chain,
            "endpoint": endpoint,
            "source": source,
            "population_id": population,
            "rate_ids": [item["rate_id"] for item in items],
            "scope": "enumerated_events_on_same_chain_population",
        }
        by_position = defaultdict(list)
        for item in items:
            position = item["site"]["start"], item["site"]["end"]
            by_position[position].append(item)
        if any(
            candidate["reaction"] != records[0]["reaction"]
            or not same_value(item_rates(candidate), item_rates(records[0]))
            for records in by_position.values()
            for candidate in records[1:]
        ):
            result.append({**entry, "status": "ambiguous_duplicate_event_sites"})
            continue
        # Changing the representation of an identical event cannot widen the
        # union. Keep the input record IDs but count each event only once.
        distinct = [records[0] for records in by_position.values()]
        if len(distinct) < 2:
            continue
        intervals = sorted(
            (decay_bounds(item_rates(item), duration) for item in distinct),
            key=lambda pair: pair[0]["lower"],
        )
        # 1 - sum(loss) equals smallest_retention - sum(other_losses).
        # Use that form to preserve small positive retention after high loss.
        lower = math.fsum(
            [intervals[0][0]["lower"], *(-event["upper"] for _, event in intervals[1:])]
        )
        if any(event["upper"] > 0 for _, event in intervals):
            lower = math.nextafter(lower, 0.0)
        result.append(
            {
                **entry,
                "status": "bounded",
                "none_of_these_events_fraction_bounds": {
                    "lower": max(0.0, lower),
                    "upper": min(retained["upper"] for retained, _ in intervals),
                },
            }
        )
    return result


def build_kinetics_report(chains, case, records, *, copies, termini):
    """Match full material and protocol metadata before interpreting any native rate."""
    if not isinstance(records, list):
        raise ValueError("kinetic rate records must be a list")
    conditions = case.get("conditions", {})
    if not isinstance(conditions, dict):
        raise ValueError("kinetics conditions must be an object")
    if not records:
        return {
            "status": "no_rate_records_supplied",
            "conditions": conditions,
            "matched": [],
            "excluded": [],
            "enumerated_event_bounds": [],
        }
    exposure = normalized_exposure(conditions)
    readout = readout_context(case, conditions)
    signature = construct_signature(
        chains,
        case.get("construct_id"),
        consistent_field("molecular_form", (case, conditions)),
        copies,
        termini,
    )
    duration = conditions.get("duration_h")
    matched, excluded, ids = [], [], set()
    for record in records:
        rate_id = record.get("rate_id") if isinstance(record, dict) else None
        if not known_text(rate_id) or rate_id in ids:
            raise ValueError("Each kinetic record requires a unique rate_id")
        ids.add(rate_id)
        if record.get("model") != KINETIC_MODEL or record.get("reference") not in (
            REFERENCE,
            SIGNAL_REFERENCE,
        ):
            excluded.append(
                {"rate_id": rate_id, "reason": "unsupported_model_or_initial_reference"}
            )
            continue
        source_exposure, source_readout = validate_scope(record, rate_id)
        point, rates = read_rate(record)
        time_range = closed_nonnegative_interval(record.get("time_range_h"), "time_range_h")
        if case.get("sequence_match_scope") in REFERENCE_SCOPES:
            reason = "query_sequence_not_exact_assayed_construct"
        elif signature is None:
            reason = "query_construct_identity_incomplete"
        elif not same_value(signature, record["construct"]):
            reason = "construct_identity_mismatch"
        elif (
            case.get("protocol_steps")
            or exposure.get("protocol_steps")
            or not same_value(exposure.get("cycles", 1), 1)
        ):
            reason = "non_single_exposure_protocol"
        elif not complete_exposure(exposure) or not same_value(exposure, source_exposure):
            reason = "exposure_mismatch_or_incomplete"
        elif not complete_readout(readout) or not same_value(readout, source_readout):
            reason = "measurement_state_or_recovery_mismatch"
        elif not numeric(duration) or not time_range[0] <= duration <= time_range[1]:
            reason = "outside_source_time_range"
        else:
            site = validate_site(record, chains)
            matched.append(calculate(record, site, point, rates, duration))
            continue
        excluded.append({"rate_id": rate_id, "reason": reason})
    status = "no_applicable_rates"
    if any(item["reference"] == REFERENCE for item in matched):
        status = "conditioned_kinetic_estimates"
    elif matched:
        status = "conditioned_parent_signal_estimates"
    return {
        "status": status,
        "conditions": conditions,
        "readout": readout,
        "matched": matched,
        "excluded": excluded,
        "enumerated_event_bounds": joint_bounds(matched, duration),
    }
