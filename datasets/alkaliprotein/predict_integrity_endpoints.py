"""Score a JSON list of cases with the frozen, native-endpoint development models.

Each case identifies task_id, domain, unit and denominator. Frozen construct,
exposure and readout IDs can resolve recorded context. Alternatively supply
chains [{sequence, role, copy}], exposure {ph, alkali, alkali_molar,
temperature_c, duration_h, cycles}, and the reviewed readout_protocol object.
Exposure metadata can include buffer and its concentration as buffer_molar.
"""

import argparse
import csv
import json
import math
from collections import defaultdict
from hashlib import sha256
from pathlib import Path
from tempfile import NamedTemporaryFile

import numpy as np
from alkali_query_inputs import (
    DEFAULT_BUFFER_OVERLAY,
    MODELS,
    TASK_FIELDS,
    WORK,
    finite_number,
    optional_object,
    parse_exposure,
    text_field,
)
from alkali_risk_score import chain_termini, composition_checks, review_sequences
from build_dataset import AMINO_ACIDS, EXPOSURE_FIELDS, canonical, digest, identifier
from endpoint_registry import RESIDUAL, endpoint_metadata
from integrity_scores import build_scorecard
from mac_training_baselines import load_embeddings, pool, read_table, sequence_features
from mac_training_external import (
    buffer_molarity,
    buffer_name,
    formulation_support,
    matched_ph_support,
    native_buffer_overlay,
    reported_formulation,
)
from train_integrity_endpoints import (
    EXPOSURE_SUPPORT,
    chain_signature,
    exposure_support,
    predict_model,
)
from verify_dataset import require

RESIDUAL_KEY = RESIDUAL, "enzyme", "percent"
AXES = {
    "P-shape": "physical_shape",
    "P-chain": "physical_chain",
    "P-assembly": "physical_assembly",
    "C-global": "chemical_global_or_site",
    "C-site": "chemical_global_or_site",
    "F-binding": "function_binding_or_activity",
    "F-enzyme": "function_binding_or_activity",
    "F-other": "function_binding_or_activity",
}
PROXY_PRIOR = "exploratory_observed_construct_prior"
EMBEDDINGS = {"esm35": "M3_35M", "esm150": "M3"}
EMBEDDING_DIMENSIONS = {"M3_35M": 480, "M3": 640}
RANGE_FIELDS = {
    "exposure_temperature_c": ("temperature_min_c", "temperature_max_c"),
    "exposure_duration_h": ("duration_min_h", "duration_max_h"),
    "exposure_cycles": ("cycles_min", "cycles_max"),
}
SUPPORT_ALIASES = {
    "exposure_duration_h": ("cumulative_contact_h",),
    "exposure_alkali_molar": ("nominal_alkali_molar",),
    "exposure_cycles": ("program_cycles", "cycle_equivalents"),
}


def input_chains(case):
    chains = case.get("chains")
    if chains is None:
        return []
    require(
        isinstance(chains, list) and all(isinstance(chain, dict) for chain in chains),
        "chains must be a list of objects",
    )
    result = []
    for chain in chains:
        sequence = text_field(chain, "sequence").strip().upper()
        require(AMINO_ACIDS.fullmatch(sequence), "Invalid protein sequence characters")
        role = text_field(chain, "role")
        copies = chain.get("copy")
        require(
            copies is None or (type(copies) is int and copies > 0),
            "Chain copy must be a positive integer",
        )
        normalized = {
            "sequence": sequence,
            "sequence_sha256": sha256(sequence.encode("ascii")).hexdigest(),
            "chain_role": role,
            "copy_number": copies,
        }
        if "chain_id" in chain:
            normalized["chain_id"] = text_field(chain, "chain_id")
        result.append(normalized)
    return result


def chain_sequences(chains):
    sequences = {
        chain.get("chain_id", str(position)): chain["sequence"]
        for position, chain in enumerate(chains, 1)
    }
    require(len(sequences) == len(chains), "Chain IDs must be unique")
    return sequences


def frozen_observations(bundle, eligible):
    population = bundle.get("training_population", "local_reviewed")
    require(
        population in {"local_reviewed", "redistribution_reviewed_public"},
        "Unknown frozen training population",
    )
    listed = [
        model["training_observation_ids"]
        for model in bundle["models"]
        if "training_observation_ids" in model
    ]
    if listed:
        require(
            len(listed) == len(bundle["models"])
            and all(
                isinstance(ids, list) and ids and all(type(oid) is str and oid for oid in ids)
                for ids in listed
            ),
            "Incomplete frozen training observation IDs",
        )
        all_ids = [oid for ids in listed for oid in ids]
        pinned_ids = set(all_ids)
        require(len(pinned_ids) == len(all_ids), "Duplicate frozen training observation IDs")
    else:
        pinned_ids = None
    if population == "local_reviewed":
        require(
            pinned_ids is None or pinned_ids == {row["observation_id"] for row in eligible},
            "Frozen local population differs from the eligible observations",
        )
        return eligible

    boundary = bundle.get("public_evaluation_boundary") or {}
    count = boundary.get("published_candidates_already_in_development")
    snapshot_sha = boundary.get("snapshot_manifest_sha256")
    require(
        type(count) is int
        and count > 0
        and isinstance(snapshot_sha, str)
        and len(snapshot_sha) == 64
        and set(snapshot_sha) <= set("0123456789abcdef"),
        "Missing frozen public population identity",
    )
    # Both the review flags and the eligible observations are covered by the checked views.
    # Legacy public locks identify the subset only when every reviewed row was in the overlap.
    reviewed = [row for row in eligible if row["redistribution"] == "reviewed"]
    if pinned_ids is not None:
        reviewed = [row for row in reviewed if row["observation_id"] in pinned_ids]
        require(
            pinned_ids == {row["observation_id"] for row in reviewed},
            "Frozen public IDs are absent or lack redistribution review",
        )
    require(len(reviewed) == count, "Frozen public population cannot be identified from the views")
    return reviewed


def load_bundle(path, views):
    bundle = json.loads(path.read_text(encoding="utf-8"))
    checks = path.with_name("metrics.json")
    if checks.is_file():
        report = json.loads(checks.read_text(encoding="utf-8"))
        require(
            report["frozen_models_sha256"] == digest(path), "Frozen endpoint model hash mismatch"
        )
    manifest_path = views / "views_manifest.json"
    require(
        bundle["views_manifest_sha256"] == digest(manifest_path),
        "Frozen views do not match model bundle",
    )
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    eligible = [
        row
        for row in read_table(views, "observations.csv", manifest)
        if row["model_eligible"] == "true"
    ]
    observed = frozen_observations(bundle, eligible)
    chains = {
        row["construct_id"]: json.loads(row["chains_json"])
        for row in read_table(views, "constructs.csv", manifest)
    }
    index = {}
    for model in bundle["models"]:
        key = tuple(model[name] for name in TASK_FIELDS)
        require(key not in index, f"Repeated frozen endpoint {key!r}")
        cohort = [row for row in observed if tuple(row[name] for name in TASK_FIELDS) == key]
        require(
            len(cohort) == model["training_rows"]
            and {row["construct_id"] for row in cohort} == set(model["construct_ids"])
            and {row["denominator"] for row in cohort} == set(model["denominators"]),
            f"{key}: frozen assay cohort differs from the model bundle",
        )
        if "training_observation_ids" in model:
            require(
                {row["observation_id"] for row in cohort} == set(model["training_observation_ids"]),
                f"{key}: frozen training observation IDs differ",
            )
        expected = {
            construct: chain_signature(chains[construct]) for construct in model["construct_ids"]
        }
        if "known_constructs" in model:
            signatures = {
                key: [tuple(chain) for chain in value]
                for key, value in model["known_constructs"].items()
            }
            require(signatures == expected, f"{key}: frozen construct signatures changed")
        bounds = exposure_support(cohort)
        require(model.get("exposure_support", bounds) == bounds, f"{key}: exposure support changed")
        lengths = [len(chain["sequence"]) for construct in expected for chain in chains[construct]]
        length_bounds = (min(lengths), max(lengths)) if lengths else None
        index[key] = (model, cohort, expected, bounds, length_bounds)
    return bundle, index, chains


def verified_embeddings(items, bundle):
    names = [item.partition("=")[0] for item in items]
    require(
        len(set(names)) == len(names) and set(names) <= set(EMBEDDINGS.values()),
        "Use at most one M3_35M and one M3 embedding cache",
    )
    vectors, metadata = load_embeddings(items)
    expected = bundle.get("embedding_checkpoints", {})
    for name, caches in metadata.items():
        definition = expected.get(name)
        require(definition is not None, f"{name}: the model bundle does not lock this encoder")
        require(
            all(
                cache["cache"].get(field) == reference
                for cache in caches
                for field, reference in definition.items()
            ),
            f"{name}: encoder or pooling configuration differs",
        )
        require(
            all(
                vector.shape == (EMBEDDING_DIMENSIONS[name],)
                for _, entries in vectors[name]
                for vector in entries.values()
            ),
            f"{name}: cache dimensions differ from the frozen encoder",
        )
    return vectors


def exposure_status(scalars, details, bounds, exact):
    statuses = {}
    for field in EXPOSURE_SUPPORT:
        # An exact frozen exposure can legitimately contain nominal or range-only metadata.
        range_fields = () if exact else RANGE_FIELDS.get(field, ())
        aliases = () if exact else SUPPORT_ALIASES.get(field, ())
        values = [scalars.get(field), *(details.get(key) for key in (*range_fields, *aliases))]
        numbers = [
            finite_number(value, field) if value not in ("", None) else None for value in values
        ]
        if range_fields:
            point, lower, upper = numbers[:3]
            if (
                (lower is not None and upper is not None and lower > upper)
                or (point is not None and lower is not None and point < lower)
                or (point is not None and upper is not None and point > upper)
            ):
                statuses[field] = "inconsistent_exposure_range"
                continue
        measured = [value for value in numbers if value is not None]
        limit = bounds[field]
        if not measured:
            statuses[field] = "not_reported"
        elif limit is None:
            statuses[field] = "not_supported_in_training"
        elif any(not limit[0] <= value <= limit[1] for value in measured):
            statuses[field] = "outside_training_range"
        else:
            statuses[field] = "within_marginal_range"
    return statuses


def reconciles(provided, recorded):
    for key, value in provided.items():
        existing = recorded.get(key)
        if isinstance(value, (int, float)) and not isinstance(value, bool):
            if existing in (None, "") or finite_number(value, key) != finite_number(existing, key):
                return False
        elif value is not None and value != existing:
            return False
    return True


def resolve_context(case, cohort):
    scalars, details = parse_exposure(case)
    protocol = optional_object(case, "readout_protocol")
    steps = case.get("protocol_steps")
    require(steps is None or isinstance(steps, list), "protocol_steps must be a list")
    raw_exposure = {name.removeprefix("exposure_"): value for name, value in scalars.items()}
    exposure_id = case.get("exposure_id")
    if not exposure_id and (raw_exposure or details):
        exposure_id = identifier("ex", [{**raw_exposure, **details}, steps or []])
    exposure_record = next((row for row in cohort if row["exposure_id"] == exposure_id), None)
    readout_id = case.get("readout_id")
    if not readout_id and protocol:
        readout_id = identifier("rd", protocol)
    readout_record = next((row for row in cohort if row["readout_id"] == readout_id), None)
    mismatches = []
    exact_exposure = bool(exposure_record)
    if exposure_record:
        reference = json.loads(exposure_record["exposure_metadata_json"])
        if not reconciles(scalars, exposure_record) or not reconciles(details, reference):
            mismatches.append("exposure_id_does_not_match_supplied_fields")
        if steps is not None and steps != json.loads(exposure_record["protocol_steps_json"]):
            mismatches.append("exposure_id_does_not_match_supplied_protocol_steps")
        recorded_scalars = {
            f"exposure_{field}": exposure_record[f"exposure_{field}"] for field in EXPOSURE_FIELDS
        }
        exact_exposure = not mismatches
        scalars = recorded_scalars if exact_exposure else {**recorded_scalars, **scalars}
        details = reference if exact_exposure else {**reference, **details}
    elif case.get("exposure_id"):
        mismatches.append("exposure_id_is_outside_endpoint_support")
    if readout_record:
        reference = json.loads(readout_record["readout_protocol_json"])
        if not reconciles(protocol, reference):
            mismatches.append("readout_id_does_not_match_supplied_protocol")
        protocol = reference
    elif readout_id:
        mismatches.append("readout_protocol_is_outside_endpoint_support")
    return scalars, details, protocol, exposure_id, readout_id, exact_exposure, mismatches


def load_residual_buffer_overlay(index, views, path=None):
    if path is None and views.resolve() == (WORK / "views").resolve():
        if RESIDUAL_KEY in index and DEFAULT_BUFFER_OVERLAY.is_file():
            path = DEFAULT_BUFFER_OVERLAY
    if path is None:
        return None, None
    require(RESIDUAL_KEY in index, "A reviewed buffer overlay requires a residual activity cohort")
    path = Path(path)
    fingerprint = digest(path)
    cohort = index[RESIDUAL_KEY][1]
    selected = {row["observation_id"]: row for row in cohort}
    with path.open(encoding="utf-8", newline="") as stream:
        overlay_ids = {row["observation_id"] for row in csv.DictReader(stream, delimiter="\t")}
    if path.resolve() == DEFAULT_BUFFER_OVERLAY.resolve() or overlay_ids != selected.keys():
        # The repository sidecar covers the complete frozen residual endpoint, including
        # locally reviewed rows that are absent from the public model. Verify before subsetting.
        manifest = json.loads((views / "views_manifest.json").read_text(encoding="utf-8"))
        cohort = [
            row
            for row in read_table(views, "observations.csv", manifest)
            if row["model_eligible"] == "true"
            and tuple(row[key] for key in TASK_FIELDS) == RESIDUAL_KEY
        ]
        require(
            {row["observation_id"]: row for row in cohort if row["observation_id"] in selected}
            == selected,
            "Frozen view observations differ from the bound residual cohort",
        )
    overlay = native_buffer_overlay(path, cohort)
    require(digest(path) == fingerprint, "Reviewed buffer overlay changed while being read")
    return {oid: overlay[oid] for oid in selected}, fingerprint


def residual_condition_coverage(row, details, cohort, overlay, recorded_buffer_exposure):
    """Describe observed protocols using a diagnostic copy of the query."""
    diagnostic_details = details
    if overlay is not None and recorded_buffer_exposure is not None:
        resolved = {
            reported_formulation(observation, overlay)
            for observation in cohort
            if observation["exposure_id"] == recorded_buffer_exposure
        }
        if len(resolved) == 1:
            ((name, molarity),) = resolved
            diagnostic_details = {
                **details,
                "buffer": name,
                "buffer_molar": None,
                "buffer_concentration_molar": molarity,
            }
    matched = matched_ph_support(row, cohort)
    try:
        buffer_name(diagnostic_details.get("buffer"))
        buffer_molarity(
            diagnostic_details.get("buffer_molar"),
            diagnostic_details.get("buffer_concentration_molar"),
        )
    except (TypeError, ValueError):
        formulation = {
            "query_buffer_status": "query_buffer_metadata_inconsistent_or_invalid",
            "formulation_metadata_basis": "reviewed_overlay"
            if overlay is not None
            else "frozen_views",
        }
    else:
        diagnostic_row = {**row, "exposure_metadata_json": canonical(diagnostic_details)}
        formulation = formulation_support(diagnostic_row, cohort, overlay)
    return {
        "training_at_same_temperature_and_duration": matched,
        "reviewed_formulation_support": formulation,
    }


def choose_recipe(model, construct, chains, cache):
    selected = model["model"]
    blocks = defaultdict(dict)
    missing = []
    for block in selected["recipe"]["blocks"]:
        if block == "condition":
            continue
        if block == "physchem" and chains:
            blocks[block][construct] = np.array(sequence_features(chains))
            continue
        if block in EMBEDDINGS and EMBEDDINGS[block] in cache and chains:
            vectors = pool(construct, chains, cache, EMBEDDINGS[block])
            if vectors is not None:
                blocks[block][construct] = np.concatenate(vectors)
                continue
        missing.append(block)
    if missing:
        return model["conditions_fallback"], {}, missing
    return selected, blocks, missing


def base_result(case):
    keys = {key: text_field(case, key) for key in TASK_FIELDS}
    reference = text_field(case, "denominator")
    meta = endpoint_metadata(keys["task_id"])
    family = meta["subendpoint"]
    return {
        **keys,
        "endpoint_id": keys["task_id"],
        "reference": reference,
        "axis": AXES.get(family),
        "scope": "site" if family == "C-site" else "global" if family == "C-global" else "endpoint",
        "measurement_kind": "raw",
        "prediction": None,
        "uncertainty": None,
        "evidence_tier": "unassigned",
        "support_status": "unavailable",
        "calibration_status": "not_assessed",
        "support": {},
        "provenance": {"native_endpoint_scope": meta["scope_note"]},
    }


def predict_case(
    case, index, recorded_chains, cache, *, buffer_overlay=None, buffer_exposure_id=None
):
    result = base_result(case)
    chains = input_chains(case)
    declared = case.get("construct_id")
    sequences = chain_sequences(chains or recorded_chains.get(declared, []))
    composition = composition_checks(sequences)
    if any(row["composition_flags"] for row in composition):
        scalars, _ = parse_exposure(case)
        ph = scalars.get("exposure_ph")
        result.update(
            support_status="out_of_domain",
            support={
                "reasons": ["sequence_composition_out_of_domain"],
                "composition": composition,
            },
            sequence_annotations=review_sequences(
                sequences,
                {
                    "ph": finite_number(ph, "exposure_ph") if ph is not None else None,
                    "alkali": scalars.get("exposure_alkali"),
                },
            ),
        )
        return result
    key = tuple(result[field] for field in TASK_FIELDS)
    if key not in index:
        result["support"]["reasons"] = ["no_frozen_model_for_task_domain_and_unit"]
        return result
    model, cohort, signatures, bounds, length_bounds = index[key]
    result["calibration_status"] = model["calibration"]
    result["provenance"].update(
        model_status=model["status"],
        training_rows=model["training_rows"],
        scored_protocols=model["scored_protocols"],
        training_evidence_tier="A",
    )
    if result["reference"] not in model["denominators"]:
        result["support"].update(reasons=["denominator_differs_from_frozen_endpoint"])
        result["support_status"] = "out_of_domain"
        return result

    scalars, details, protocol, exposure, readout, exact_exposure, reasons = resolve_context(
        case, cohort
    )
    terminals = chain_termini(case)
    if any(terminals.values()):
        result["support"]["declared_chain_termini"] = terminals
        reasons.append("chain_terminal_chemistry_not_in_frozen_signature")
    ranges = exposure_status(scalars, details, bounds, exact_exposure)
    result["support"].update(exposure=ranges, exposure_id=exposure, readout_id=readout)
    row = {
        **scalars,
        "exposure_alkali": scalars.get("exposure_alkali") or "",
        "exposure_metadata_json": canonical(details),
        "readout_protocol_json": canonical(protocol),
        "construct_id": declared or "query",
        "denominator": result["reference"],
    }
    if "inconsistent_exposure_range" in ranges.values():
        reasons.append("requested_exposure_fields_inconsistent")
    conflicts = {
        "requested_exposure_fields_inconsistent",
        "readout_id_does_not_match_supplied_protocol",
        "exposure_id_does_not_match_supplied_fields",
        "exposure_id_does_not_match_supplied_protocol_steps",
    }
    if key == RESIDUAL_KEY and conflicts.isdisjoint(reasons):
        result["support"].update(
            residual_condition_coverage(
                row,
                details,
                cohort,
                buffer_overlay,
                exposure if exact_exposure else buffer_exposure_id,
            )
        )
    if key == RESIDUAL_KEY and length_bounds is not None:
        minimum, maximum = length_bounds
        query_lengths = {chain: len(sequence) for chain, sequence in sequences.items()}
        outside = [chain for chain, size in query_lengths.items() if not minimum <= size <= maximum]
        result["support"]["chain_length"] = {
            "training_min_aa": minimum,
            "training_max_aa": maximum,
            "query_by_chain_aa": query_lengths,
            "outside_training_range": outside,
        }
        if outside:
            reasons.append("sequence_length_outside_training_range")
    if any(
        status in {"outside_training_range", "not_supported_in_training"}
        for status in ranges.values()
    ):
        reasons.append("requested_exposure_exceeds_endpoint_support")
    if reasons:
        result["support"]["reasons"] = reasons
        result["support_status"] = "out_of_domain"
        return result
    if readout is None:
        result["support"]["reasons"] = ["reviewed_readout_protocol_required"]
        return result
    if key == RESIDUAL_KEY and not sequences:
        result["support"]["reasons"] = ["sequence_required_for_residual_activity"]
        return result
    if not exact_exposure and any(
        ranges[field] == "not_reported" for field, limit in bounds.items() if limit is not None
    ):
        result["support"]["reasons"] = ["exposure_information_insufficient_for_marginal_check"]
        return result

    if not chains and declared in signatures:
        chains = recorded_chains[declared]
    observed_constructs = {
        construct
        for construct, signature in signatures.items()
        if chains and chain_signature(chains) == signature
    }
    if declared in signatures and declared not in observed_constructs:
        result["support"].update(reasons=["construct_id_does_not_match_supplied_chains"])
        result["support_status"] = "out_of_domain"
        return result
    same_context = any(
        row["construct_id"] in observed_constructs
        and (declared is None or row["construct_id"] == declared)
        and row["exposure_id"] == exposure
        and row["readout_id"] == readout
        and row["denominator"] == result["reference"]
        for row in cohort
    )
    observed_families = {
        row["family_id"] for row in cohort if row["construct_id"] in observed_constructs
    }
    known_family = bool(observed_families) or case.get("family_id") in model["family_ids"]
    result["support"].update(
        construct="observed_chain_signature"
        if observed_constructs
        else "unverified_or_new_construct",
        context="observed_construct_exposure_readout" if same_context else "development_scope_only",
    )
    if model["status"] == PROXY_PRIOR and not same_context:
        result["support"]["reasons"] = [
            "observed_construct_exposure_and_readout_required_for_proxy_prior"
        ]
        return result
    if model["status"] == "within_family_development_candidate" and not known_family:
        result["support"]["reasons"] = ["outside_validated_within_family_scope"]
        result["support_status"] = "out_of_domain"
        return result
    if case.get("family_id") and observed_families and case["family_id"] not in observed_families:
        result["support"]["reasons"] = ["family_id_does_not_match_observed_construct"]
        result["support_status"] = "out_of_domain"
        return result
    construct = row["construct_id"]
    fitted, blocks, missing = choose_recipe(model, construct, chains, cache)
    if missing:
        result["support"]["fallback"] = {"missing_blocks": missing, "recipe": "conditions"}
    if fitted is None:
        result["support"]["reasons"] = ["required_model_inputs_unavailable"]
        return result
    predicted = float(predict_model([row], fitted, blocks)[0])
    require(math.isfinite(predicted), "Nonfinite frozen model prediction")
    result.update(
        model_id=fitted["recipe"]["name"],
        prediction=predicted,
        evidence_tier="A_observed_context" if same_context else "A_training_reference_only",
        support_status="limited",
    )
    result["provenance"]["estimate_kind"] = (
        "observed_context_endpoint_prior"
        if model["status"] == PROXY_PRIOR
        else "development_estimate"
    )
    return result


def predict_batch(cases, models, views, embeddings=(), *, buffer_overlay=None):
    require(
        isinstance(cases, list) and all(isinstance(case, dict) for case in cases),
        "Cases must be a JSON list of objects",
    )
    bundle, index, chains = load_bundle(models, views)
    cache = verified_embeddings(embeddings, bundle)
    overlay, overlay_hash = load_residual_buffer_overlay(index, views, buffer_overlay)
    rows = []
    for index_number, case in enumerate(cases, 1):
        endpoint = predict_case(case, index, chains, cache, buffer_overlay=overlay)
        if endpoint["scope"] == "site" and case.get("site_id"):
            endpoint["site_id"] = text_field(case, "site_id")
        score_rows = (
            [endpoint]
            if endpoint["axis"] and (endpoint["scope"] != "site" or endpoint.get("site_id"))
            else []
        )
        rows.append(
            {
                "case_id": case.get("case_id", str(index_number)),
                "endpoint": endpoint,
                "scorecard": build_scorecard(score_rows),
            }
        )
    return {
        "schema_version": 1,
        "model_bundle_sha256": digest(models),
        **({"buffer_overlay_sha256": overlay_hash} if overlay_hash else {}),
        "cases": rows,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cases", type=Path, required=True)
    parser.add_argument("--models", type=Path, default=MODELS)
    parser.add_argument("--views", type=Path, default=WORK / "views")
    parser.add_argument("--output", type=Path)
    parser.add_argument("--buffer-overlay", type=Path, help="Reviewed exposure buffer metadata TSV")
    parser.add_argument(
        "--embedding",
        action="append",
        default=[],
        help="M3_35M=/path/cache.npz or M3=/path/cache.npz",
    )
    args = parser.parse_args()
    cases = json.loads(args.cases.read_text(encoding="utf-8"))
    result = predict_batch(
        cases, args.models, args.views, args.embedding, buffer_overlay=args.buffer_overlay
    )
    encoded = json.dumps(result, indent=2, allow_nan=False) + "\n"
    if args.output is None:
        print(encoded, end="")
        return
    require(
        args.output.suffix == ".json"
        and not args.output.resolve().is_relative_to(args.views.resolve())
        and args.output.resolve()
        not in {
            args.cases.resolve(),
            args.models.resolve(),
            args.models.with_name("metrics.json").resolve(),
            *(path.resolve() for path in (args.buffer_overlay, DEFAULT_BUFFER_OVERLAY) if path),
            *(Path(f"{item.partition('=')[2]}.json").resolve() for item in args.embedding),
        },
        "Write to a separate output JSON file",
    )
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with NamedTemporaryFile(
        mode="w", encoding="utf-8", dir=args.output.parent, delete=False
    ) as stream:
        stage = Path(stream.name)
        try:
            stream.write(encoded)
            stream.close()
            stage.replace(args.output)
        finally:
            stage.unlink(missing_ok=True)


if __name__ == "__main__":
    main()
