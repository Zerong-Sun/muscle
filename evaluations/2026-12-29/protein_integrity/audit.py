"""Recheck the archived bias outputs and a single-material exposure panel, offline."""

import argparse
import csv
import hashlib
import json
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[3]
INPUTS = {
    "panel": "properties/sources/kronsbein.csv",
    "contrasts": "datasets/alkaliprotein/mpnn_bias/example/contrasts.csv",
    "draws": "evaluations/2026-12-26/alkali_dynamic/draws.csv",
    "paths": "evaluations/2026-12-26/phase3_execution/path_audit.csv",
}
CONDITIONS = (
    "pH",
    "Temperature [°C]",
    "Oxidation [% tBHP]",
    "Glycation [M Glucose]",
    "Light [lux]",
)
MEASUREMENTS = ("HMW [%]", "LC_CDR1_Dea1_N030 [%]", "SPR_HER2 [%]")


def read(key):
    with (ROOT / INPUTS[key]).open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def frozen_view():
    path = ROOT / "outputs/alkali-mac-training/views/observations.csv"
    with path.open(encoding="utf-8-sig", newline="") as stream:
        rows = list(csv.DictReader(stream))
    usable = [r for r in rows if r["model_eligible"] == "true"]
    damage = [r for r in usable if r["domain"] in {"physical", "chemical"}]
    return {
        "sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
        "observations": len(rows),
        "eligible": len(usable),
        "domains": Counter(r["domain"] for r in usable),
        "tasks": Counter(r["task_id"] for r in usable),
        "physical_chemical_constructs": len({r["construct_id"] for r in damage}),
    }


def early_readout(target_day=10, require_day20=False):
    """Extrapolate using only the untreated comparator and day 5."""
    path = (
        ROOT
        / "outputs/alkali-mac-training/optimization-v2/source-review"
        / "yan-igg1-ph85-sites/alkaline_deamidation_time_series.tsv"
    )
    with path.open(encoding="utf-8-sig", newline="") as stream:
        rows = list(csv.DictReader(stream, delimiter="\t"))
    series = defaultdict(dict)
    for r in rows:
        if (r["exposure_ph"], r["temperature_c"]) != ("8.5", "37"):
            raise ValueError("Unexpected exposure")
        if r["status"] == "not tested":
            continue
        key = r["material"], r["author_residue"], r["sample_scope"]
        day = int(r["exposure_days"])
        if r["status"] != "reported" or day in series[key]:
            raise ValueError("Unreviewed or duplicate observation")
        series[key][day] = float(r["deamidation_percent"])
        baseline = float(r["unstressed_percent"])
        if series[key].setdefault(0, baseline) != baseline:
            raise ValueError("Inconsistent untreated comparator")
    result = {
        "sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
        "time_cells": len(rows),
        "reported": sum(len(v) - 1 for v in series.values()),
    }
    groups = defaultdict(list)
    for (material, site, scope), obs in series.items():
        if not {0, 5, 10}.issubset(obs) or (require_day20 and 20 not in obs):
            continue
        if scope == "joint peptide signal":
            group = "joint_peptide"
        elif scope == "single reported Asn":
            group = "preparation_flag" if site == "HC Asn315" else "single"
        else:
            raise ValueError("Unexpected assay scope")
        guesses = np.array([obs[0], obs[5], obs[0] + target_day / 5 * (obs[5] - obs[0])])
        groups[group].append((material, np.abs(obs[target_day] - guesses)))
    methods = ("unchanged_baseline", "carry_day5", "linear")
    for group, records in groups.items():
        per_material = defaultdict(list)
        for material, error in records:
            per_material[material].append(error)
        means = [np.mean(v, axis=0) for v in per_material.values()]
        pooled = np.mean([v for _, v in records], axis=0)
        result[group] = {
            "series": len(records),
            "materials": len(means),
            "series_mae_pp": dict(zip(methods, pooled.round(6).tolist(), strict=True)),
            "material_mae_pp": dict(
                zip(methods, np.mean(means, axis=0).round(6).tolist(), strict=True)
            ),
        }
    return result


def bias_audit():
    rows = read("contrasts")
    levels = defaultdict(set)
    for r in rows:
        levels[r["structure"], r["chain"], r["index1"]].add(float(r["bias"]))
    draws = read("draws")
    paths = read("paths")
    return {
        "substitutions": len(rows),
        "unique_esm_deltas": len({float(r["esm_delta_pp"]) for r in rows}),
        "unique_biases": len({float(r["bias"]) for r in rows}),
        "positions_by_number_of_biases": dict(sorted(Counter(map(len, levels.values())).items())),
        "draws": len(draws),
        "different_static_dynamic": sum(r["static"] != r["dynamic"] for r in draws),
        "path_reasons": Counter(r["reason"] for r in paths),
        "max_affected_probability": max(float(r["max_affected_mass"]) for r in paths),
    }


def predict(x, y, test):
    """Fit each outcome separately. Only training rows determine regression coefficients."""
    coef, _, rank, _ = np.linalg.lstsq(x[~test], y[~test], rcond=None)
    if rank != x.shape[1]:
        raise ValueError("Unsupported covariate in held-out fold")
    return x[test] @ coef


def errors(truth, estimates):
    # Score raw linear predictions, even if they fall outside the physical range.
    values = np.mean(np.abs(truth - estimates), axis=0)
    return dict(zip(MEASUREMENTS, values.round(6).tolist(), strict=True))


def panel_audit():
    rows = read("panel")
    ids = [int(r["run"]) for r in rows]
    if sorted(ids) != list(range(1, 65)):
        raise ValueError("Expected the 64 distinct Kronsbein runs")
    x = np.array([[float(r[key]) for key in CONDITIONS] for r in rows])
    y = np.array([[float(r[key].removesuffix("%")) for key in MEASUREMENTS] for r in rows])
    if not (np.isfinite(x).all() and np.isfinite(y).all()):
        raise ValueError("Missing or non-finite measurement")
    ph, temp = x[:, 0], x[:, 1]
    cells, labels = np.unique(x[:, :2], axis=0, return_inverse=True)
    stress, groups = np.unique(x[:, 2:], axis=0, return_inverse=True)
    labels, groups = labels.ravel(), groups.ravel()
    known = np.eye(len(cells))[labels]
    oracle = np.array([np.median(y[labels == i], axis=0) for i in range(len(cells))])
    result = {
        "runs": len(ids),
        "ph_temperature_cells": len(cells),
        "stress_groups": len(stress),
        "in_sample_mae_floor_pp": errors(y, oracle[labels]),
        "ph9_40C_by_run": {
            k: dict(zip(MEASUREMENTS, v.tolist(), strict=True))
            for k, v, use in zip(ids, y, (ph == 9) & (temp == 40), strict=True)
            if use
        },
    }
    # Known pH and temperature, new co-stressor combination. All occurrences travel together.
    # For the separate pH 9 exercise, fit a quadratic curve at each temperature using pH < 9.
    high = ph == 9
    poly = np.column_stack((np.ones(len(ph)), ph - 7, (ph - 7) ** 2))
    curves = np.column_stack((poly, poly * (temp == 40)[:, None]))
    for name, extra in (("base", x[:, :0]), ("with_stressors", x[:, 2:])):
        estimates = np.full_like(y, np.nan)
        for i in range(len(stress)):
            test = groups == i
            estimates[test] = predict(np.column_stack((known, extra)), y, test)
        if not np.isfinite(estimates).all():
            raise ValueError("Incomplete fold coverage")
        high_pred = predict(np.column_stack((curves, extra)), y, high)
        # Sensitivity check. SPR is relative to a standard and can legitimately exceed 100.
        bounded = estimates.copy()
        bounded[:, :2] = bounded[:, :2].clip(0, 100)
        result[name] = {
            "held_out_stressor_mae_pp": errors(y, estimates),
            "bounded_stressor_mae_pp": errors(y, bounded),
            "out_of_range_counts": dict(
                zip(MEASUREMENTS[:2], (bounded != estimates).sum(axis=0)[:2].tolist(), strict=True)
            ),
            "held_out_ph9_mae_pp": errors(y[high], high_pred),
            "held_out_ph9_runs": int(high.sum()),
        }
    return result


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--local-view", action="store_true", help="Also read local frozen inputs.")
    args = cli.parse_args()
    print(
        json.dumps(
            {
                "sha256": {
                    p: hashlib.sha256((ROOT / p).read_bytes()).hexdigest() for p in INPUTS.values()
                },
                "bias": bias_audit(),
                "panel": panel_audit(),
                **(
                    {
                        "local_view": frozen_view(),
                        "day10": early_readout(),
                        "same_series_day10": early_readout(10, True),
                        "same_series_day20": early_readout(20, True),
                    }
                    if args.local_view
                    else {}
                ),
            },
            indent=2,
            ensure_ascii=False,
            allow_nan=False,
        )
    )
