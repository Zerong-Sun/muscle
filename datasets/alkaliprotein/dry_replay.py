"""Read-only check of archived paired diagnostics and matched enzyme predictions."""

import argparse
import json
import math
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations
from pathlib import Path
from statistics import fmean, median

import audit_blend_limits as history
import audit_ch1_folds as ch1
import audit_matched_modalities as views

SUMS = "a254b4b9bb64bbe93a292f84a647e57f88d736e96d71a9499fd5bd48041e0156"
METRICS = "5101ea88cbb1c0b8eeb0c6b29ba15d7c1d8665ac363fc96a9883fd4f02681864"
MODELS = (
    "M0",
    "M1",
    "M1_rbf",
    "M2_sequence_only",
    "M2",
    "M2_rbf",
    "M3",
    "M3_rbf",
    "M3_35M",
    "M3_35M_rbf",
    "M4",
    "M5",
    "M6",
)
CONTROLS = {"M1": "condition_baseline", "M3_35M": "esm35_baseline"}
GAPS = (0, 2, 5, 10, 15, 20)
TIE = 1e-9


def _previous(directory):
    # Do not import recheck.py. Its module body writes the previous results.
    sums = directory / "SHA256SUMS"
    if views._hash(sums) != SUMS:
        raise ValueError("Unexpected prior diagnostic manifest")
    for line in sums.read_text().splitlines():
        digest, filename = line.split()
        if views._hash(directory / filename) != digest:
            raise ValueError(f"Prior diagnostic mismatch: {filename}")
    return json.loads((directory / "results.json").read_text())


def _compare(current, prior):
    """Check every historical field, allowing only harmless float roundoff."""
    if isinstance(prior, dict) and isinstance(current, dict) and current.keys() == prior.keys():
        for key in prior:
            _compare(current[key], prior[key])
    elif isinstance(prior, list) and isinstance(current, list) and len(current) == len(prior):
        for a, b in zip(current, prior, strict=True):
            _compare(a, b)
    elif isinstance(prior, float) or isinstance(current, float):
        if not math.isclose(current, prior, abs_tol=1e-10, rel_tol=0):
            raise ValueError("Historical numeric mismatch")
    elif current != prior:
        raise ValueError("Historical summary mismatch")


def _matched(rows, labels, controls):
    table = {model: {} for model in MODELS}
    for row in rows:
        if (row["protocol"], row["cohort"], row["task_id"]) != (
            views.STRICT,
            "matched_ephod",
            views.ENZYME,
        ):
            continue
        model, k = row["model"], row["observation_id"]
        if model not in table or k not in labels or k in table[model]:
            raise ValueError("Unknown or duplicate matched key")
        if row["fold_id"] != labels[k]["fold_id"]:
            raise ValueError("Mismatched fold")
        views._distance({"domain": "enzyme"} | row, labels[k])
        value = Fraction(row["prediction"])
        if model in CONTROLS and abs(value - controls[CONTROLS[model]][k]) > 1e-10:
            raise ValueError("Inconsistent prediction across control archives")
        table[model][k] = value
    if any(column.keys() != labels.keys() for column in table.values()):
        raise ValueError("Incomplete matched predictions")
    return table


def _read(outputs, prior):
    root = outputs / "alkali-mac-training"
    obs, groups, controls, _, hashes = history._read_inputs(outputs)
    directory = root / "views"
    source = directory / "source_groups.csv"
    hashes[source.name] = views._hash(source)
    _compare(hashes, prior["enzyme_sha256"])
    manifest = json.loads((directory / "views_manifest.json").read_text())
    labels = views._labels(directory, manifest)
    meta = views._unique(views._rows(source), "observation_id")
    if (
        len(obs) != 62
        or labels.keys() != obs.keys()
        or any(
            labels[i]["group_id"] != groups[i]
            or meta[i]["joint_group_40"] != groups[i]
            or not meta[i]["exact_chain_group"]
            or not meta[i]["experiment_series_id"]
            for i in obs
        )
    ):
        raise ValueError("Inconsistent strict cohort or chain groups")

    run = root / "ephod/matched-baselines"
    metrics = run / "development_metrics.json"
    if views._hash(metrics) != METRICS:
        raise ValueError("Unverified matched baseline metadata")
    info = json.loads(metrics.read_text())
    if info["views_manifest_sha256"] != hashes["views_manifest.json"] or (
        info["identity_threshold_pct"] != 40
    ):
        raise ValueError("Incorrect matched archive scope")
    counts = Counter(r["fold_id"] for r in labels.values())
    folds = views._unique(
        (
            r
            for r in info["folds"]
            if r["protocol"] == views.STRICT
            and r["task_id"] == views.ENZYME
            and r["cohort"] == "matched_ephod"
        ),
        "fold_id",
    )
    if folds.keys() != counts.keys() or any(
        (r["status"], r["held_rows"], r["train_rows"]) != ("scored", counts[k], 62 - counts[k])
        for k, r in folds.items()
    ):
        raise ValueError("Inconsistent matched fold coverage")
    digest = info["prediction_table_sha256"]
    table = _matched(views._rows(run / "development_predictions.csv", digest), labels, controls)
    hashes.update(
        {
            "development_metrics.json": METRICS,
            "development_predictions.csv": digest,
            "prior_SHA256SUMS": SUMS,
        }
    )
    return obs, meta, groups, controls, table, hashes


def _pairs(obs, meta, groups, fixed):
    """Block by study, readout, denominator and fixed factor before enumerating pairs."""
    blocks = defaultdict(list)
    varying = "construct_id" if fixed == "exposure_id" else "exposure_id"
    for i, row in obs.items():
        key = tuple(row[k] for k in ("study_id", "readout_id", "denominator", fixed))
        if not all(key) or not row[varying]:
            raise ValueError("Missing pair identity")
        blocks[key].append(i)
    pairs, total = [], 0
    for block in blocks.values():
        for i, j in combinations(block, 2):
            if obs[i][varying] == obs[j][varying]:
                continue
            same_chain = meta[i]["exact_chain_group"] == meta[j]["exact_chain_group"]
            if groups[i] != groups[j] or same_chain != (fixed == "construct_id"):
                raise ValueError("Incompatible group or chain for paired comparison")
            total += 1
            a, b = history._interval(obs[i])
            c, d = history._interval(obs[j])
            # Orient differences so a positive predicted gap agrees with the observation.
            if a > d:
                pairs.append((i, j, float(a - d), float(b - c)))
            elif c > b:
                pairs.append((j, i, float(c - b), float(d - a)))
    return total, pairs


def _by_unit(scores):
    totals = sorted([sum(v), len(v)] for v in scores.values())
    return {
        "equal_weight": fmean(s / n for s, n in totals),
        "correct_plus_half_ties_and_total": totals,
    }


def _performance(obs, groups, pairs, values):
    by_study, by_group = defaultdict(list), defaultdict(list)
    gaps, scores = [], []
    below, inside = 0, 0
    for i, j, lo, hi in pairs:
        delta = float(values[i] - values[j])
        point = 0.5 if abs(delta) <= TIE else int(delta > 0)
        scores.append((lo, point))
        gaps.append(abs(delta))
        below += abs(delta) < lo
        inside += lo <= delta <= hi
        by_study[obs[i]["study_id"]].append(point)
        by_group[groups[i]].append(point)
    count = Counter(score for _, score in scores)
    return {
        "correct": count[1],
        "opposite": count[0],
        "ties": count[0.5],
        "median_abs_gap_pp": median(gaps),
        "max_abs_gap_pp": max(gaps),
        "smaller_than_observed_minimum": below,
        "signed_gap_in_observed_range": inside,
        "gap_sensitivity_correct_total": {
            f"above_{t}_pp": [
                sum(lo > t and s == 1 for lo, s in scores),
                sum(lo > t for lo, _ in scores),
            ]
            for t in GAPS
        },
        "study": _by_unit(by_study),
        "independent_group": _by_unit(by_group),
    }


def _summary(obs, groups, pairs, table):
    return {
        "distinct_direction": len(pairs),
        "min_measured_gap_median_pp": median(lo for _, _, lo, _ in pairs),
        "studies": len({obs[i]["study_id"] for i, *_ in pairs}),
        "independent_groups": len({groups[i] for i, *_ in pairs}),
        "models": {m: _performance(obs, groups, pairs, p) for m, p in table.items()},
    }


def _axis(obs, meta, groups, controls, table, fixed, previous):
    total, pairs = _pairs(obs, meta, groups, fixed)
    summary = _summary(obs, groups, pairs, table)
    series = defaultdict(list)
    for pair in pairs:
        i, j = pair[:2]
        same = meta[i]["experiment_series_id"] == meta[j]["experiment_series_id"]
        series["same" if same else "different"].append(pair)
    counts = {
        "all_pairs": total,
        "distinct_direction": len(pairs),
        "min_measured_gap_median_pp": summary["min_measured_gap_median_pp"],
        "same_series": len(series.get("same", [])),
    }
    replay = {m: _performance(obs, groups, pairs, controls[m]) for m in CONTROLS.values()}
    _compare(counts | replay, previous)
    for name, old in CONTROLS.items():
        _compare(summary["models"][name], replay[old])
    if len(series) > 1:
        summary["by_series"] = {
            k: _summary(obs, groups, part, table) for k, part in sorted(series.items())
        }
    return counts | summary | {"excluded_overlap": total - len(pairs)}


def _bounds(x, y, interval):
    # Outside the two predictions the absolute-error difference is constant.
    # Projecting each edge onto the span of predictions also handles censoring.
    def diff(t):
        z = min(max(x, y), max(t, min(x, y)))
        return abs(x - z) - abs(y - z)

    return sorted(map(diff, interval))


def _limits(obs, groups, controls):
    study, group = defaultdict(list), defaultdict(list)
    for key, row in obs.items():
        bounds = _bounds(
            controls["esm35_baseline"][key],
            controls["condition_baseline"][key],
            history._interval(row),
        )
        study[row["study_id"]].append(bounds)
        group[groups[key]].append(bounds)
    return {
        field: [
            fmean(fmean(pair[j] for pair in block) for block in buckets.values()) for j in (0, 1)
        ]
        for field, buckets in (("study", study), ("independent_group", group))
    }


def _ch1(outputs):
    root = outputs / "alkali-score-v0.1"
    train, splits = root / "data/train.csv", root / "data/splits.csv"
    ch1._check(train, ch1.DATA)
    ch1._check(splits, ch1.SPLITS)
    old = views._unique(
        (
            r
            for r in ch1.read_csv(train)
            if r["scaffold_family"] == "synthetic_tpr" and r["endpoint"] == "bli_binding_response"
        ),
        "measurement_id",
    )
    held = ch1._membership(ch1.read_csv(splits), old.keys())
    forecasts = ch1._archive(root, old, held)
    models = ["chemistry_ridge", "esm_35m", "esm_8m"]
    patterns = Counter()
    totals = {str(t): [0] * (len(models) + 1) for t in GAPS}
    if len(old) != 16 or len(set(held.values())) != 5:
        raise ValueError("Unexpected CH1 cohort")
    for fold in sorted(set(held.values())):
        rows = sorted((float(old[k]["label_value"]), k) for k, v in held.items() if v == fold)
        for (lo, i), (hi, j) in combinations(rows, 2):
            if lo == hi:
                continue
            gaps = [forecasts[m][j] - forecasts[m][i] for m in models]
            if any(not math.isfinite(g) or abs(g) <= TIE for g in gaps):
                raise ValueError("Unexpected tied or nonfinite CH1 gap")
            bits = [int(g > 0) for g in gaps]
            patterns["".join(map(str, bits))] += 1
            for threshold in GAPS:
                if hi - lo > threshold:
                    for pos, n in enumerate([1, *bits]):
                        totals[str(threshold)][pos] += n
    return {
        "models": models,
        "comparisons": sum(patterns.values()),
        "studies": len({v["source_family"] for v in old.values()}),
        "correctness_patterns": dict(sorted(patterns.items())),
        "count_and_correct_above_gap_pp": totals,
        "archive_sha256": [ch1.DATA, ch1.SPLITS, *(x[1] for x in ch1.ARCHIVES.values())],
    }


def run_audit(outputs: Path) -> dict:
    prior = _previous(outputs / "alkaliprotein/dry-diagnostics-2026-12-13")
    obs, meta, groups, controls, table, hashes = _read(outputs, prior)
    common = "common_truth_absolute_error_difference_pp"
    result = {common: _limits(obs, groups, controls), "synthetic_ch1": _ch1(outputs)}
    for key, value in result.items():
        _compare(value, prior[key])
    for axis in ("exposure", "construct"):
        name = "enzyme_same_" + axis
        result[name] = _axis(obs, meta, groups, controls, table, axis + "_id", prior[name])
    return result | {
        "previous_verified": True,
        "coverage": {
            "rows": len(obs),
            "models": len(table),
            "independent_groups": len(set(groups.values())),
        },
        "checks": hashes,
        "scope": "Retrospective matched_ephod, joint_strict, 40% split. Gaps in percentage "
        "points. Only strictly disjoint observed intervals determine direction. Predicted gaps "
        "within 1e-9 of zero receive half credit. Pairs share observations. Common truth bounds "
        "compare 35M minus conditions on the same unknown label, not sampling uncertainty.",
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--outputs", type=Path, default=Path("outputs"))
    print(json.dumps(run_audit(parser.parse_args().outputs), indent=2, allow_nan=False))
