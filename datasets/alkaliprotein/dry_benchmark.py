"""Join comparable retrospective summaries. Never export row-level predictions."""

import math
from collections import defaultdict
from pathlib import Path
from statistics import fmean

import audit_blend_limits as hist
import dry_replay
from dry_model_review import OFFICIAL

NAMES = OFFICIAL | {k + "_rbf": OFFICIAL[k] + "_rbf" for k in ("M1", "M2", "M3", "M3_35M")}


def macro(errors, grouping):
    grouped = defaultdict(list)
    for key, loss in errors.items():
        grouped[grouping[key]].append(loss)
    return fmean(fmean(v) for v in grouped.values())


def run_audit(outputs: Path):
    prior = dry_replay._previous(outputs / "alkaliprotein/dry-diagnostics-2026-12-13")
    obs, _, groups, _, pred, hashes = dry_replay._read(outputs, prior)
    studies = {k: r["study_id"] for k, r in obs.items()}
    point = {k for k, r in obs.items() if r["label_kind"] == "point"}
    if pred.keys() != NAMES.keys() or len(point) != 12:
        raise ValueError("Unexpected matched coverage")
    metrics = {}
    for code, data in pred.items():
        e = {k: float(hist._loss(p, hist._interval(obs[k]))) for k, p in data.items()}
        metrics[NAMES[code]] = {
            "study_interval_mae": macro(e, studies),
            "group_interval_mae": macro(e, groups),
            "pooled_interval_mae": fmean(e.values()),
            "pooled_interval_rmse": math.sqrt(fmean(x * x for x in e.values())),
            "point_mae": fmean(e[k] for k in sorted(point)),
            "point_rmse": math.sqrt(fmean(e[k] ** 2 for k in sorted(point))),
        }
    return dict(rows=len(obs), points=len(point), methods=metrics, aliases=NAMES, checks=hashes)


def rows(d, previous):
    records = []
    seen = set()

    def add(panel, task, split, model, metric, unit, n, value, reason=""):
        key = (panel, task, split, model, metric)
        if key in seen or (value is None) != bool(reason) or n < 0:
            raise ValueError(f"Inconsistent result {key}")
        if value is not None:
            if not n or not math.isfinite(value):
                raise ValueError("Unusable value")
            if unit == "fraction" and not 0 <= value <= 1:
                raise ValueError("Proportion out of range")
            if unit == "rank" and not -1.00000001 <= value <= 1.00000001:
                raise ValueError("Invalid rank statistic")
        seen.add(key)
        records.append(
            dict(
                zip(("panel", "task", "split", "model", "metric"), key, strict=True),
                unit=unit,
                n=n,
                estimate=value,
                unavailable_reason=reason,
            )
        )

    main = d["model_review"]["enzyme"]
    strict = main["endpoint"]
    for panel in ("public_endpoints", "frozen"):
        for task, protocols in previous[panel]["performance"].items():
            for protocol, block in protocols.items():
                for method, v in block["study_macro_interval_mae_pp"].items():
                    add(
                        panel,
                        task,
                        protocol,
                        method,
                        "study_interval_mae",
                        "pp",
                        block["observations"],
                        v,
                    )
                for method, v in block.get("point_mae_pp", {}).items():
                    add(
                        panel,
                        task,
                        protocol,
                        method,
                        "point_mae",
                        "pp",
                        block["label_counts"].get("point", 0),
                        v,
                        "no_points" if v is None else "",
                    )
    add(
        "public_endpoints",
        strict,
        "joint_strict",
        "all",
        "study_interval_mae",
        "pp",
        0,
        None,
        "insufficient_independent_training_support",
    )
    for key, item in d["benchmark"]["methods"].items():
        for metric, value in item.items():
            add(
                "matched_ephod",
                strict,
                "joint_strict",
                key,
                metric,
                "pp",
                d["benchmark"]["points" if metric.startswith("point_") else "rows"],
                value,
            )
    for panel, block in [("merged_models", main)] + [
        (k, d["structure_review"][k]) for k in ("matched", "experimental", "predicted")
    ]:
        for weight in ("study", "group"):
            for key, value in block[weight + "_macro_mae_pp"].items():
                add(
                    panel,
                    strict,
                    "joint_strict",
                    key,
                    weight + "_interval_mae",
                    "pp",
                    block["coverage"]["rows"],
                    value,
                )
    for key, scores in d["source_controls"]["controls"].items():
        for level, value in scores.items():
            add(
                "reporting_control",
                strict,
                "joint_strict",
                key,
                level.split("_")[0] + "_interval_mae",
                "pp",
                main["coverage"]["rows"],
                value,
            )
    for axis in ("enzyme_same_exposure", "enzyme_same_construct"):
        block = d["replay"][axis]
        n = block["distinct_direction"]
        for key, b in block["models"].items():
            for metric, value, unit in (
                ("concordance", (b["correct"] + 0.5 * b["ties"]) / n, "fraction"),
                ("group_concordance", b["independent_group"]["equal_weight"], "fraction"),
                ("study_concordance", b["study"]["equal_weight"], "fraction"),
                ("median_abs_gap", b["median_abs_gap_pp"], "pp"),
                ("signed_gap_hit", b["signed_gap_in_observed_range"] / n, "fraction"),
            ):
                add(axis, strict, "joint_strict", NAMES[key], metric, unit, n, value)
    for scenario, scene in d["mechanism_review"]["scenarios"].items():
        for panel, block in scene["panels"].items():
            for key, item in block["methods"].items():
                for metric, unit in (
                    ("half_credit", "fraction"),
                    ("rho", "rank"),
                    ("tau_b_retention_aligned", "rank"),
                ):
                    v = item[metric] if item else None
                    reason = (
                        ("incomplete_coverage" if not item else "undefined_rank")
                        if v is None
                        else ""
                    )
                    add(
                        panel,
                        "binding",
                        scenario,
                        key,
                        metric,
                        unit,
                        (block["pairs"] if metric == "half_credit" else block["rows"])
                        if item
                        else 0,
                        v,
                        reason,
                    )
    for key, item in previous["ch1_folds"]["methods"].items():
        for metric in ("half_credit", "fold_macro_half_credit", "mae_pp"):
            if metric in item:
                v = item[metric]
                add(
                    "synthetic_tpr_ch1_affinity",
                    "binding",
                    "within_fold",
                    key,
                    metric,
                    "pp" if metric == "mae_pp" else "fraction",
                    16 if metric == "mae_pp" else item["total"],
                    v,
                    "no_numeric_predictions" if v is None else "",
                )
    sites = d["site_metrics"]
    for panel, task, block in [("lu", k, v) for k, v in sites["lu"].items()] + [
        ("delmar", "deamidation", sites["delmar"])
    ]:
        for subset, item in block.items():
            if isinstance(item, dict) and "m1" in item:
                for name in ("m1", "baseline"):
                    if subset == "within_antibody_pair_weighted":
                        add(
                            panel,
                            task,
                            subset,
                            name,
                            "concordance",
                            "fraction",
                            item["pairs"],
                            item[name],
                        )
                        continue
                    for stat, v in item[name].items():
                        add(panel, task, subset, name, stat, "fraction", item["sites"], v)
    for name, test in d["model_review"]["phopt"]["test"].items():
        for subset, item in test.items():
            for metric, v in item.items():
                if metric != "rows":
                    add(
                        "phopt",
                        "catalytic_optimum",
                        subset,
                        name,
                        metric,
                        "pH",
                        item["rows"],
                        v,
                        "empty_stratum" if v is None else "",
                    )
    for name in ("ProteinMPNN", "MaskRGNN"):
        add(
            "format_only",
            "retention",
            "no_paired_assay",
            name,
            "mae",
            "pp",
            0,
            None,
            "no_linked_measurements",
        )
    add(
        "calibration",
        strict,
        "independent",
        "esm35m",
        "radius_90",
        "pp",
        0,
        None,
        "no_independent_calibration",
    )
    return sorted(
        records, key=lambda x: tuple(x[k] for k in ("panel", "task", "split", "model", "metric"))
    )


def sensitivity(d):
    return [
        dict(
            scenario=scene,
            panel=p,
            exclude_through_pp=row["exclude_through_pp"],
            retained_pairs=row["retained_pairs"],
            retained_share=row["retained_share"],
            **row["half_credit"],
        )
        for scene, section in d["mechanism_review"]["scenarios"].items()
        for p, panel in section["panels"].items()
        for row in panel["gap_curve"]
    ]
