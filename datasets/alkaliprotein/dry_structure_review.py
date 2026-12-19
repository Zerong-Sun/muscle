"""Source-stratified audit of archived enzyme errors. No inference or fitting."""

import argparse
import json
from collections import Counter, defaultdict
from pathlib import Path
from statistics import fmean

import audit_matched_modalities as base

SOURCE = {"experimental": "experimental", "af2_public_seed_msa": "predicted"}
CONDITION = ("exposure_ph", "exposure_temperature_c", "exposure_duration_h")
PILOTS = ("af2-local", "af2-public-msa", "af2-seed-sensitivity", "structure-pilot-audit")


def _load_errors(root, pilot, labels, matched, source_hash, views_hash):
    # Reuse the frozen replay checks, adding the archived training-only constant.
    result = {base.SEQUENCE: {}, base.STRUCTURE: {}}
    hashes = {}
    for size, directory in base.RUNS.items():
        meta = json.loads((pilot / directory / "development_metrics.json").read_text())
        base._provenance(meta, size, root, pilot, source_hash, views_hash)
        base._check_folds(meta["folds"], labels, matched)
        hashes[size] = meta["prediction_table_sha256"]
        rows = list(base._rows(pilot / directory / "development_predictions.csv", hashes[size]))
        models = base._errors(rows, labels, matched.keys())
        aliases = base.FEATURES | {
            "M0": "constant",
            "M3": f"esm{size}",
            "M7": f"esm{size}_quality",
            "M8": f"esm{size}_geometry",
        }
        for cohort, values in models.items():
            controls = base._unique(
                (
                    r
                    for r in rows
                    if r["model"] == "M0"
                    and r["cohort"] == cohort
                    and r["task_id"] == base.ENZYME
                    and r["protocol"] == base.STRICT
                ),
                "observation_id",
            )
            if controls.keys() != values["M1"].keys() or any(
                r["fold_id"] != labels[k]["fold_id"] for k, r in controls.items()
            ):
                raise ValueError("Misaligned constant control")
            values["M0"] = {
                k: base._distance(r | {"domain": "enzyme"}, labels[k]) for k, r in controls.items()
            }
            for name, errors in values.items():
                if result[cohort].setdefault(aliases[name], errors) != errors:
                    raise ValueError("Controls disagree between replays")
    return result[base.SEQUENCE], result[base.STRUCTURE], hashes


def _coverage(labels):
    return {
        "rows": len(labels),
        "label_kinds": dict(Counter(v["label_kind"] for v in labels.values())),
        **{
            k: len({v[k] for v in labels.values()})
            for k in ("study_id", "group_id", "construct_id")
        },
    }


def _summary(models, labels, *, paired=True):
    if not labels:
        raise ValueError("Empty review stratum")
    values = {m: {k: pred[k] for k in labels} for m, pred in models.items()}
    studies = {m: base._group_means(v, labels, "study_id") for m, v in values.items()}
    groups = {m: base._group_means(v, labels, "group_id") for m, v in values.items()}
    report = {
        "coverage": _coverage(labels),
        "study_macro_mae_pp": {m: fmean(v.values()) for m, v in studies.items()},
        "group_macro_mae_pp": {m: fmean(v.values()) for m, v in groups.items()},
    }
    if not paired:
        return report
    pairs = {
        "conditions": ("conditions", "constant"),
        "sequence_only": ("sequence_only", "constant"),
        "conditions_sequence": ("conditions_sequence", "conditions"),
        "conditions_given_sequence": ("conditions_sequence", "sequence_only"),
    }
    for size in base.RUNS:
        name = f"esm{size}"
        pairs[name] = (name, "conditions")
        pairs[f"{name}_vs_sequence"] = (name, "conditions_sequence")
        pairs[f"{name}_quality"] = (f"{name}_quality", name)
        pairs[f"{name}_geometry"] = (f"{name}_geometry", f"{name}_quality")
    report["paired"] = {}
    for key, (model, reference) in pairs.items():
        delta = [v - groups[reference][g] for g, v in groups[model].items()]
        report["paired"][key] = {
            "model": model,
            "reference": reference,
            "group_delta_pp": fmean(delta),
            "groups_improved": sum(d < 0 for d in delta),
            "groups_tied": sum(d == 0 for d in delta),
            "groups": len(delta),
        }
    return report


def _overlap(left, right):
    def common(*fields):
        def keys(records):
            return {tuple(r[k] for k in fields) for r in records.values()}

        return len(keys(left) & keys(right))

    return {
        k: common(k)
        for k in ("construct_id", "study_id", "group_id", "family_id", "exact_chain_group")
    } | {
        "study_condition_readout": common("study_id", *CONDITION, "readout_protocol_json"),
    }


def _repeats(labels, sources):
    def count_repeated(*fields):
        counts = Counter(tuple(r[k] for k in fields) for r in labels.values())
        return sum(c > 1 for c in counts.values())

    by_study, archived, included = defaultdict(set), defaultdict(set), defaultdict(set)
    for r in labels.values():
        by_study[r["construct_id"]].add(r["study_id"])
    for r in sources:
        key = r["construct_id"]
        archived[key].add(r["source"])
        if r["role"] == "geometry_available":
            included[key].add(r["source"])
    both = {k for k, v in archived.items() if len(v) > 1}
    return {
        "exact_chains": len({r["exact_chain_group"] for r in labels.values()}),
        "repeated_constructs": count_repeated("construct_id"),
        "cross_study_constructs": sum(len(v) > 1 for v in by_study.values()),
        "repeated_construct_condition_cells": count_repeated("construct_id", *CONDITION),
        "both_sources_archived": len(both),
        "rows_with_both_archived": sum(v["construct_id"] in both for v in labels.values()),
        "both_sources_scored": sum(len(v) > 1 for v in included.values()),
    }


def _pilot_inventory(root, manifest, sources, eligible):
    """Count distinct coordinate files separately from scored observations."""
    expected, archived, observed = {}, set(), defaultdict(set)
    for r in sources:
        key = r["construct_id"]
        if expected.setdefault(key, r["sequence_sha256"]) != r["sequence_sha256"]:
            raise ValueError("Conflicting chain across structure sources")
        if r["source"] == "af2_public_seed_msa":
            archived.add((key, r["coordinate_sha256"]))
    for directory in PILOTS:
        for path in sorted((root / directory).rglob("pilot_results.json")):
            pilot = json.loads(path.read_text())
            for task in pilot["tasks"]:
                key = task["construct_id"]
                if key not in eligible:
                    continue
                coord = path.parent / task["task"] / "unrelaxed.pdb"
                digest = task["artifacts_sha256"]["unrelaxed.pdb"]
                if (
                    pilot["snapshot_manifest_sha256"] != manifest["snapshot_manifest_sha256"]
                    or expected.get(key) != task["sequence_sha256"]
                    or base._hash(coord) != digest
                ):
                    raise ValueError("Pilot coordinate or snapshot mismatch")
                observed[key].add(digest)
    if not archived.issubset({(k, d) for k, v in observed.items() for d in v}):
        raise ValueError("Incomplete pilot archive")
    return {
        "predicted_coordinate_files": sum(map(len, observed.values())),
        "constructs_with_predictions": len(observed),
        "multiple_predicted_files": sum(len(v) > 1 for v in observed.values()),
    }


def run_audit(outputs: Path) -> dict:
    root = outputs / "alkali-mac-training"
    pilot = root / "structure-qc/formal-pilot"
    views = root / "views/views_manifest.json"
    manifest = json.loads(views.read_text())
    labels = base._labels(views.parent, manifest)
    groups = base._rows(
        views.parent / "source_groups.csv", manifest["tables"]["source_groups.csv"]["sha256"]
    )
    links = base._unique((g for g in groups if g["observation_id"] in labels), "observation_id")
    for key, record in labels.items():
        link = links[key]
        if (
            not link["exact_chain_group"]
            or link["joint_group_40"] != record["group_id"]
            or any(link[k] != record[k] for k in ("construct_id", "study_id", "family_id"))
        ):
            raise ValueError("Inconsistent source group")
        record["exact_chain_group"] = link["exact_chain_group"]
        for field in CONDITION:
            record[field] = float(record[field])
        record["readout_protocol_json"] = json.dumps(
            json.loads(record["readout_protocol_json"]), sort_keys=True
        )
    src = pilot / "structure_feature_sources.csv"
    eligible = {r["construct_id"] for r in labels.values()}
    sources = [r for r in base._rows(src) if r["construct_id"] in eligible]
    selected = base._unique(
        (r for r in sources if r["role"] == "geometry_available"), "construct_id"
    )
    core = {r["construct_id"] for r in sources if r["role"] == "core_geometry_reference"}
    strata = {"experimental": {}, "predicted": {}, "missing": {}}
    for key, r in labels.items():
        item = selected.get(r["construct_id"])
        strata[SOURCE[item["source"]] if item else "missing"][key] = r
    experimental, predicted, missing = (
        strata["experimental"],
        strata["predicted"],
        strata["missing"],
    )
    matched = experimental | predicted
    source_hash, views_hash = base._hash(src), base._hash(views)
    full, subset, hashes = _load_errors(root, pilot, labels, matched, source_hash, views_hash)
    covered, uncovered = (
        _summary(full, matched, paired=False),
        _summary(full, missing, paired=False),
    )
    return {
        "endpoint": base.ENZYME,
        "protocol": base.STRICT,
        "checks": {
            "views_sha256": views_hash,
            "sources_sha256": source_hash,
            "prediction_sha256": hashes,
        },
        "matched": _summary(subset, matched),
        "experimental": _summary(subset, experimental),
        "predicted": _summary(subset, predicted),
        "overlap": _overlap(experimental, predicted),
        "selection": {
            "full_on_matched": covered,
            "missing": uncovered,
            "overlap": _overlap(matched, missing),
            "core_only_constructs": len(core),
            "core_only_rows": sum(v["construct_id"] in core for v in missing.values()),
            "missing_minus_covered_study_mae_pp": {
                k: v - covered["study_macro_mae_pp"][k]
                for k, v in uncovered["study_macro_mae_pp"].items()
            },
        },
        "repeats": _repeats(labels, sources) | _pilot_inventory(root, manifest, sources, eligible),
        "scope": "Strict enzyme interval MAE in percentage points. Positive deltas increase "
        "error. Source strata use the same coverage-restricted fits and share groups and "
        "studies but differ in constructs. Selection slices use full-cohort fits. Sequence "
        "features include composition, length, chain and local features. Quality includes "
        "source. Condition cells use pH, temperature and duration. Coordinate hashes "
        "identify files only.",
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--outputs", type=Path, default=Path("outputs"))
    print(json.dumps(run_audit(parser.parse_args().outputs), indent=2, allow_nan=False))
