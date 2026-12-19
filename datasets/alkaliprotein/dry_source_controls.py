"""Strict-fold reporting-pattern controls and blocked diagnostics for archived outputs only."""

import argparse
import json
import math
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations, permutations
from pathlib import Path
from statistics import fmean, median

import audit_blend_limits as history
import audit_matched_modalities as views
import dry_model_review as review
import dry_uncertainty as uncertainty

CONDITION = "condition_baseline"
ESM = "esm35_baseline"
REPORT_HASH = "e45d22203088beb312b864fb0d2a1ed5336b33256d69c1777d83a0f44550e9ae"
MATCHED_HASH = "5101ea88cbb1c0b8eeb0c6b29ba15d7c1d8665ac363fc96a9883fd4f02681864"
FIVE = ("M2", "M3", "M3_35M", "M4", "M6")
EXPANDED = (*FIVE, "M2_sequence_only", "M2_rbf", "M3_rbf", "M3_35M_rbf", "M5")
TRIPLET = ("exposure_ph", "exposure_temperature_c", "exposure_duration_h")
EXPOSURE_FIELDS = (*TRIPLET, "exposure_alkali", "exposure_alkali_molar", "exposure_cycles")
STRUCTURED = {
    "exposure_metadata_json": ("buffer", "calcium_added_mm"),
    "readout_protocol_json": ("ph", "temperature_c", "substrate", "buffer"),
}


def _load(outputs):
    obs, groups, predictions, _, hashes = history._read_inputs(outputs)
    if hashes["report.json"] != REPORT_HASH or len(obs) != 62:
        raise ValueError("Unexpected frozen rounds")
    root = outputs / "alkali-mac-training"
    directory = root / "views"
    metrics = root / "ephod-training/endpoint-round-2/metrics.json"
    if views._hash(metrics) != uncertainty.PINNED["ephod-training/endpoint-round-2/metrics.json"]:
        raise ValueError("Unexpected historical folds")
    hashes["metrics.json"] = views._hash(metrics)
    manifest = json.loads((directory / "views_manifest.json").read_text())
    hashes["source_groups.csv"] = manifest["tables"]["source_groups.csv"]["sha256"]
    source = views._unique(
        views._rows(directory / "source_groups.csv", hashes["source_groups.csv"]), "observation_id"
    )
    splits = list(views._rows(directory / "split_manifest.csv", hashes["split_manifest.csv"]))
    folds = views._unique(
        (
            f
            for f in json.loads(metrics.read_text())["folds"]
            if f["task_id"] == history.TASK and f["protocol"] == "joint_strict"
        ),
        "fold_id",
    )
    labels = views._labels(directory, manifest)
    uncertainty._folds(labels, splits, source, folds)
    for k, r in obs.items():
        if (
            labels[k]["group_id"] != groups[k]
            or any(
                not r[name] or r[name] != source[k][name]
                for name in ("study_id", "source_id", "construct_id", "parent_id", "family_id")
            )
            or not source[k]["experiment_series_id"]
        ):
            raise ValueError("Inconsistent source relationship")
        r["series"] = source[k]["experiment_series_id"]
        r["chain_group"] = source[k]["exact_chain_group"]
    if len({(r["construct_id"], r["chain_group"]) for r in obs.values()}) != len(
        {r["chain_group"] for r in obs.values()}
    ):
        raise ValueError("Shared chains would need joint assignment")
    return obs, groups, predictions, hashes


def _mask(row):
    """Only presence bits. Neither numerical settings nor record/assay names enter the key."""
    bits = [row[k] not in ("", None) for k in EXPOSURE_FIELDS]
    for container, fields in STRUCTURED.items():
        metadata = json.loads(row[container] or "{}")
        bits.extend(metadata.get(k) not in ("", None) for k in fields)
    return tuple(bits)


def _buckets(keys, attr):
    result = defaultdict(list)
    for k in keys:
        result[attr[k]].append(k)
    return result


def _macro(data, attr):
    return fmean(fmean(data[k] for k in block) for block in _buckets(data, attr).values())


def _center(keys, intervals, studies, tie="lower"):
    """Training minimizer of study-equal interval distance. Break ties to the left by default.

    All lower bounds are finite. The slope starts at minus the number of studies,
    increasing by one within-study observation weight at each finite endpoint.
    """
    counts = Counter(studies[k] for k in keys)
    change = Counter()
    for k in keys:
        lo, hi = intervals[k]
        if not math.isfinite(lo) or not lo <= hi:
            raise ValueError("Expected finite lower bounds")
        for edge in (lo, hi):
            if math.isfinite(edge):
                change[edge] += Fraction(1, counts[studies[k]])
    slope = -len(counts)
    edges = sorted(change)
    for i, edge in enumerate(edges):
        slope += change[edge]
        if slope >= 0:
            if not slope and i + 1 < len(edges) and tie != "lower":
                upper = edges[i + 1]
                return upper if tie == "upper" else (edge + upper) / 2
            return edge
    raise ValueError("No eligible training evidence")


def _controls(groups, studies, masks, intervals, tie="lower"):
    # Stratum-specific constants ignore all identity fields except study balancing.
    constants, stratified, support = {}, {}, Counter()
    for group, held in _buckets(groups, groups).items():
        train = [k for k in groups if groups[k] != group]
        if {studies[k] for k in held} & {studies[k] for k in train}:
            raise ValueError("Study crosses the strict boundary")
        fallback = _center(train, intervals, studies, tie)
        cells = _buckets(train, masks)
        for mask, members in _buckets(held, masks).items():
            donors = cells.get(mask, [])
            support[str(len({groups[k] for k in donors}))] += len(members)
            local = _center(donors, intervals, studies, tie) if donors else fallback
            for k in members:
                constants[k], stratified[k] = fallback, local
    return constants, stratified, dict(sorted(support.items()))


def _support(obs, groups, masks):
    def counts(field):
        cells = _buckets(obs, {k: r[field] for k, r in obs.items()})
        return {
            "distinct": len(cells),
            "multiple_masks": sum(len({masks[k] for k in cell}) > 1 for cell in cells.values()),
            "multiple_groups": sum(len({groups[k] for k in cell}) > 1 for cell in cells.values()),
        }

    by_field = {f: counts(f) for f in ("source_id", "study_id", "family_id", "readout_id")}
    if by_field["source_id"]["multiple_groups"] or by_field["study_id"]["multiple_groups"]:
        raise ValueError("Source crosses a strict fold")
    cells = _buckets(obs, masks)
    triplets = _buckets(obs, {k: tuple(float(r[x]) for x in TRIPLET) for k, r in obs.items()})
    shared = [ids for ids in triplets.values() if len({groups[i] for i in ids}) > 1]
    return {
        "fields": by_field,
        "patterns": len(cells),
        "pattern_sizes": sorted(map(len, cells.values())),
        "single_study_patterns": sum(
            len({obs[k]["study_id"] for k in ids}) == 1 for ids in cells.values()
        ),
        "numeric_triplets": len(triplets),
        "cross_group_triplets": len(shared),
        "cross_group_triplet_rows": sum(map(len, shared)),
        "cross_group_triplet_and_mask_rows": sum(
            any(groups[i] != groups[j] and masks[i] == masks[j] for j in cell)
            for cell in shared
            for i in cell
        ),
        "source_fallback_rows": len(obs),
        "source_effect_identified": False,
        "mask_fields": [
            *EXPOSURE_FIELDS,
            *(f"{c}.{k}" for c, keys in STRUCTURED.items() for k in keys),
        ],
    }


def _losses(values, intervals):
    return {k: history._loss(v, intervals[k]) for k, v in values.items()}


def _shared_shift(keys, studies, cells, predictions, loss):
    """Bound the part of the MAE gain sensitive to within-block prediction differences."""
    if not keys:
        return None
    delta = {k: predictions[ESM][k] - predictions[CONDITION][k] for k in keys}
    blocks = _buckets(keys, cells)
    residual = {}
    for members in blocks.values():
        level = median(delta[k] for k in members)
        residual.update({k: abs(delta[k] - level) for k in members})
    gain = _macro({k: loss[CONDITION][k] - loss[ESM][k] for k in keys}, studies)
    cap = _macro(residual, studies)
    return dict(
        rows=len(keys),
        studies=len({studies[k] for k in keys}),
        blocks=len(blocks),
        absolute_prediction_change_pp=_macro({k: abs(x) for k, x in delta.items()}, studies),
        gain_pp=gain,
        within_block_mae_change_bound_pp=cap,
        common_shift_gain_range_pp=[gain - cap, gain + cap],
    )


def _credit(value):
    return 2 if value > 1e-9 else 0 if value < -1e-9 else 1


def _rank_blocks(obs, groups, intervals, predictions, candidate=ESM):
    """Permute complete prediction profiles, never individual time points."""
    profiles = defaultdict(dict)
    fields = (
        "study_id",
        "source_id",
        "parent_id",
        "denominator",
        "readout_id",
        "exposure_id",
        "series",
    )
    for k, r in obs.items():
        cell = (groups[k], *(r[f] for f in fields))
        profile = profiles[r["construct_id"]]
        if cell in profile:
            raise ValueError("Repeated measurement within a comparison cell")
        profile[cell] = k
    blocks = defaultdict(list)
    for profile in profiles.values():
        blocks[tuple(sorted(profile))].append(profile)

    null, group_credit = Counter({0: 1}), defaultdict(list)
    counts = Counter()
    baseline, observed, tested, all_pairs, n_blocks = 0, 0, 0, 0, 0
    for signature, members in blocks.items():
        if len(members) < 2:
            continue
        indices = tuple(range(len(members)))
        ranked = []
        for a, b in combinations(indices, 2):
            for cell in signature:
                all_pairs += 1
                x, y = intervals[members[a][cell]], intervals[members[b][cell]]
                if x[0] > y[1]:
                    ranked.append((a, b, cell))
                elif y[0] > x[1]:
                    ranked.append((b, a, cell))
        if not ranked:
            continue
        n_blocks += 1
        tested += len(ranked)

        def contrast(order, members=members, ranked=ranked):
            return sum(
                _credit(
                    predictions[candidate][members[order[a]][c]]
                    - predictions[candidate][members[order[b]][c]]
                )
                - _credit(
                    predictions[CONDITION][members[order[a]][c]]
                    - predictions[CONDITION][members[order[b]][c]]
                )
                for a, b, c in ranked
            )

        base = sum(
            _credit(predictions[CONDITION][members[a][c]] - predictions[CONDITION][members[b][c]])
            for a, b, c in ranked
        )
        counts.update(
            _credit(predictions[candidate][members[a][c]] - predictions[candidate][members[b][c]])
            for a, b, c in ranked
        )
        change = contrast(indices)
        observed += change
        baseline += base
        group_credit[signature[0][0]].append((change, len(ranked)))
        dist = Counter(contrast(permutation) for permutation in permutations(indices))
        updated = Counter()
        for old, n in null.items():
            for value, m in dist.items():
                updated[old + value] += n * m
        null = updated
    if not tested:
        return {"pairs": all_pairs, "resolved": 0, "status": "no_comparable_blocks"}
    n = sum(null.values())
    group_deltas = [
        sum(x for x, _ in v) / (2 * sum(t for _, t in v)) for v in group_credit.values()
    ]
    return dict(
        pairs=all_pairs,
        resolved=tested,
        excluded_overlap=all_pairs - tested,
        blocks=n_blocks,
        strict_groups=len(group_credit),
        conditions_half_credit=baseline / (2 * tested),
        correct=counts[2],
        tied=counts[1],
        opposite=counts[0],
        **(
            {"esm35_half_credit": (observed + baseline) / (2 * tested)}
            if candidate == ESM
            else {"half_credit": (observed + baseline) / (2 * tested)}
        ),
        gain=observed / (2 * tested),
        group_macro_gain=fmean(group_deltas),
        positive_groups=sum(x > 0 for x in group_deltas),
        tie_groups=sum(x == 0 for x in group_deltas),
        negative_groups=sum(x < 0 for x in group_deltas),
        permutations=n,
        two_sided_reference_tail=sum(v for k, v in null.items() if abs(k) >= abs(observed)) / n,
        reference_gain_range=[min(null) / (2 * tested), max(null) / (2 * tested)],
    )


def _holm(values):
    """Holm step-down adjustment, valid for arbitrary dependence given valid inputs."""
    adjusted = {}
    peak = 0.0
    for rank, (name, tail) in enumerate(sorted(values.items(), key=lambda item: item[1])):
        if not 0 <= tail <= 1:
            raise ValueError("Invalid reference tail")
        peak = max(peak, min(1.0, (len(values) - rank) * tail))
        adjusted[name] = peak
    return adjusted


def _all_same_exposure(obs, groups, intervals, predictions):
    """Unrestricted descriptive denominator before whole-profile matching."""
    bins = defaultdict(list)
    for k, r in obs.items():
        bins[groups[k], r["study_id"], r["readout_id"], r["denominator"], r["exposure_id"]].append(
            k
        )
    rows = []
    pairs = 0
    for cell in bins.values():
        for a, b in combinations(cell, 2):
            if obs[a]["construct_id"] == obs[b]["construct_id"]:
                continue
            pairs += 1
            if intervals[a][0] > intervals[b][1]:
                rows.append((a, b))
            elif intervals[b][0] > intervals[a][1]:
                rows.append((b, a))
    scores = {}
    for m, values in predictions.items():
        counts = Counter(_credit(values[a] - values[b]) for a, b in rows)
        scores[m] = dict(correct=counts[2], tied=counts[1], opposite=counts[0])
    return dict(pairs=pairs, resolved=len(rows), models=scores)


def _extra_ranks(outputs, obs, groups, intervals, original, hashes):
    root = outputs / "alkali-mac-training"
    path = root / "ephod/matched-baselines"
    meta_path = path / "development_metrics.json"
    if views._hash(meta_path) != MATCHED_HASH:
        raise ValueError("Unrecognized matched model archive")
    meta = json.loads(meta_path.read_text())
    if (
        meta["views_manifest_sha256"] != hashes["views_manifest.json"]
        or meta["identity_threshold_pct"] != 40
    ):
        raise ValueError("Incompatible historical model cohort")
    hashes["matched_metrics.json"] = MATCHED_HASH
    hashes["matched_predictions.csv"] = meta["prediction_table_sha256"]
    directory = root / "views"
    labels = views._labels(directory, json.loads((directory / "views_manifest.json").read_text()))
    review._folds(meta["folds"], labels, "matched_ephod")
    aliases = {m: m for m in (*EXPANDED, "M1")}
    collected = {}
    review._collect(
        views._rows(path / "development_predictions.csv", meta["prediction_table_sha256"]),
        labels,
        "matched_ephod",
        aliases,
        collected,
    )
    matched = {m: {k: collected[m, k] for k in obs} for m in aliases}
    for name, reference in (("M1", CONDITION), ("M3_35M", ESM)):
        if any(abs(matched[name][k] - original[reference][k]) > 1e-10 for k in obs):
            raise ValueError("Unmatched condition or ESM35 baseline")
    matched[CONDITION] = matched.pop("M1")
    full = _all_same_exposure(obs, groups, intervals, matched)
    full["models"]["M1"] = full["models"].pop(CONDITION)
    stats = {m: _rank_blocks(obs, groups, intervals, matched, m) for m in EXPANDED}
    first = stats["M3_35M"]
    common = (
        "pairs",
        "resolved",
        "excluded_overlap",
        "blocks",
        "strict_groups",
        "permutations",
        "conditions_half_credit",
    )
    if any(result[k] != first[k] for k in common for result in stats.values()):
        raise ValueError("Mismatched permutation denominators")
    for family, field in ((FIVE, "holm_5"), (EXPANDED, "holm_10")):
        adjusted = _holm({m: stats[m]["two_sided_reference_tail"] for m in family})
        for m, value in adjusted.items():
            stats[m][field] = value
    return dict(
        post_hoc=True,
        five_branch_family=list(FIVE),
        expanded_family=list(EXPANDED),
        **{k: first[k] for k in common},
        models={
            m: {k: v for k, v in result.items() if k not in common} for m, result in stats.items()
        },
        before_profile_matching=full,
        scope="M1 denotes conditions, M2 adds composition, length and local chain features. "
        "These are historical enzyme baselines, separate from mechanism indices. "
        "Holm adjusted two-sided permutation tails for five requested branches and "
        "all ten construct-sensitive matched branches, conditional on exchangeability. "
        "These post-hoc families do not account for earlier exploration or other endpoints.",
    )


def run_audit(outputs: Path) -> dict:
    obs, groups, predictions, hashes = _load(outputs)
    studies = {k: r["study_id"] for k, r in obs.items()}
    masks = {k: _mask(r) for k, r in obs.items()}
    intervals = {k: history._interval(r) for k, r in obs.items()}
    support = _support(obs, groups, masks)
    plain, masked, counts = _controls(groups, studies, masks, intervals)
    support["matching_training_groups_by_row"] = counts
    methods = {
        "constant": plain,
        "missingness_only": masked,
        CONDITION: predictions[CONDITION],
        ESM: predictions[ESM],
    }
    loss = {m: _losses(v, intervals) for m, v in methods.items()}
    controls = {
        m: {
            "study_macro_pp": _macro(v, studies),
            "group_macro_pp": _macro(v, groups),
            "pooled_pp": fmean(v.values()),
        }
        for m, v in loss.items()
    }
    controls["unseen_source_only"] = controls["constant"].copy()
    sensitivity = {}
    for rule in ("lower", "midpoint", "upper"):
        a, b, _ = _controls(groups, studies, masks, intervals, rule)
        sensitivity[rule] = dict(
            constant=_macro(_losses(a, intervals), studies),
            missingness_only=_macro(_losses(b, intervals), studies),
        )
    historical = [_macro(_losses(v, intervals), studies) for v in predictions.values()]
    cells = {
        k: (r["study_id"], r["readout_id"], r["denominator"], r["exposure_id"])
        for k, r in obs.items()
    }
    sizes = Counter(cells.values())
    shared = {
        "study": _shared_shift(list(obs), studies, studies, predictions, loss),
        "protocol_exposure": _shared_shift(list(obs), studies, cells, predictions, loss),
        "multi_construct_cells": _shared_shift(
            [k for k in obs if sizes[cells[k]] > 1], studies, cells, predictions, loss
        ),
    }
    return dict(
        checks=dict(rows=len(obs), groups=len(set(groups.values())), sha256=hashes),
        support=support,
        controls=controls,
        tie_sensitivity_study_macro_pp=sensitivity,
        historical_study_macro_range_pp=[min(historical), max(historical)],
        shared_shift=shared,
        rank_blocks=_rank_blocks(obs, groups, intervals, predictions),
        extra_rank_blocks=_extra_ranks(outputs, obs, groups, intervals, predictions, hashes),
        scope={
            "controls": "Study-equal smallest training interval MAE minimizer per strict fold. "
            "Missingness uses only structured field availability. Unseen sources or patterns "
            "fall back to the training constant. Errors are percentage points. "
            "Alternative plateau choices use training endpoints only. The ten-model "
            "historical range excludes the retrospective controls.",
            "shift": "Positive gain means lower ESM35 error. A block's median prediction "
            "change uses no labels. The study-equal mean absolute deviation bounds the effect of "
            "replacing all changes with that median because interval distance is 1-Lipschitz. "
            "This is a historical decomposition, not a deployable predictor or causal attribution.",
            "rank": "Same source, study, parent, series, protocol, denominator and full exposure "
            "profile. Whole prediction trajectories are jointly reassigned within each block. "
            "Half credit for ties. The exact reference tail assumes exchangeability, which is "
            "unverified. No independent-validation or causal claim.",
        },
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--outputs", type=Path, default=Path("outputs"))
    print(json.dumps(run_audit(parser.parse_args().outputs), indent=2, allow_nan=False))
