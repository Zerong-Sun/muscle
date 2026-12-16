"""Aggregate evidence for condition-specific preferences in frozen AlkaliProtein views."""

import argparse
import csv
import hashlib
import json
from collections import Counter, defaultdict
from itertools import combinations
from pathlib import Path
from statistics import mean

from audit_blend_limits import TASK, _interval, _read_inputs

HEAT = TASK + "_heat"
MODELS = ("condition_baseline", "esm35_baseline")
CONTEXT = ("study_id", "parent_id", "task_id", "unit", "denominator", "readout_id")
AXES = ("exposure_ph", "exposure_temperature_c", "exposure_duration_h")


def direction(a, b):
    """Strict separation only. Touching intervals do not determine an order."""
    return int(a[0] > b[1]) - int(b[0] > a[1])


def audit_task(rows, sequences, groups=None, predictions=None):
    blocks = defaultdict(dict)
    for row in rows:
        key = tuple(row[k] for k in (*CONTEXT, "batch_id", "exposure_id"))
        if not all(key) or not all(row[k] for k in AXES):
            continue
        if row["unit"] != "percent" or row["denominator"] != "same_construct_untreated":
            raise ValueError("Unexpected residual activity scale")
        seq = sequences[row["construct_id"]]
        if not seq or seq in blocks[key]:
            raise ValueError("Resolve missing sequences or replicates before pairing")
        blocks[key][seq] = row

    series = defaultdict(list)
    counts = Counter()
    scores = {m: defaultdict(list) for m in MODELS}
    strict_groups = set()
    for block in blocks.values():
        for a, b in combinations(sorted(block), 2):
            left, right = block[a], block[b]
            x, y = _interval(left), _interval(right)
            order = direction(x, y)
            counts["pairs"] += 1
            if order:
                counts["ordered"] += 1
                if predictions is not None:
                    i, j = left["observation_id"], right["observation_id"]
                    if groups[i] != groups[j]:
                        raise ValueError("Inconsistent holdout within comparison")
                    strict_groups.add(groups[i])
                    for model in MODELS:
                        delta = predictions[model][i] - predictions[model][j]
                        score = 0.5 if abs(delta) <= 1e-9 else float(delta * order > 0)
                        scores[model][left["study_id"]].append(score)
            context = tuple(left[k] for k in CONTEXT)
            series[context, a, b].append((left, (x[0] - y[1], x[1] - y[0]), order))

    result = {
        "eligible_rows": len(rows),
        "rows_in_matched_blocks": sum(len(b) for b in blocks.values() if len(b) > 1),
        "matched_blocks": sum(len(b) > 1 for b in blocks.values()),
        "pair_condition_comparisons": counts["pairs"],
        "strictly_ordered": counts["ordered"],
        "distinct_pairs_within_context": len(series),
        "ordered_studies": len({c[0] for (c, _, _), s in series.items() if any(t[2] for t in s)}),
    }
    for axis in AXES:
        repeated, changed, flipped = set(), set(), set()
        for key, points in series.items():
            for (r, d, sign), (s, e, other) in combinations(points, 2):
                # Compare one recorded axis at a time, keeping readout and formulation fixed.
                if float(r[axis]) == float(s[axis]):
                    continue
                if any(float(r[k]) != float(s[k]) for k in AXES if k != axis):
                    continue
                if any(
                    r[k] != s[k]
                    for k in (
                        "exposure_alkali",
                        "exposure_alkali_molar",
                        "exposure_cycles",
                        "exposure_metadata_json",
                        "protocol_steps_json",
                    )
                ):
                    continue
                repeated.add(key)
                if direction(d, e):
                    changed.add(key)
                if sign * other == -1:
                    flipped.add(key)
        result[axis] = dict(
            repeated=len(repeated), separated_gaps=len(changed), reversals=len(flipped)
        )
    if predictions is not None:
        result["ordered_strict_groups"] = len(strict_groups)
        for model, studies in scores.items():
            flat = [x for values in studies.values() for x in values]
            result[model] = {
                "correct": flat.count(1),
                "ties": flat.count(0.5),
                "incorrect": flat.count(0),
                "study_macro_concordance": round(mean(mean(v) for v in studies.values()), 5)
                if studies
                else None,
            }
    return result


def audit(outputs):
    frozen, groups, predictions, _, hashes = _read_inputs(outputs)
    root = outputs / "alkali-mac-training/views"
    manifest = json.loads((root / "views_manifest.json").read_text())
    path = root / "constructs.csv"
    digest = hashlib.sha256(path.read_bytes()).hexdigest()
    if digest != manifest["tables"][path.name]["sha256"]:
        raise ValueError("Construct table changed")
    hashes[path.name] = digest
    with path.open(newline="") as stream:
        chains = {r["construct_id"]: json.loads(r["chains_json"]) for r in csv.DictReader(stream)}
    sequences = {k: v[0]["sequence_sha256"] for k, v in chains.items() if len(v) == 1}
    with (root / "observations.csv").open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    eligible = [r for r in rows if r["model_eligible"] == "true"]
    heat = [r for r in eligible if r["task_id"] == HEAT]
    acid = [r for r in rows if r["exposure_ph"] and float(r["exposure_ph"]) < 7]
    sites = [r for r in rows if json.loads(r["site_measurements_json"])]
    return {
        "inputs_sha256": hashes,
        "observations": len(rows),
        "eligible_by_task": dict(Counter(r["task_id"] for r in eligible)),
        "ph_below_7_by_task": dict(Counter(r["task_id"] for r in acid)),
        "ph_below_7_eligible": sum(r["model_eligible"] == "true" for r in acid),
        "chemical_domain_rows": sum(r["domain"] == "chemical" for r in rows),
        "site_annotated_rows": len(sites),
        "site_annotated_eligible": sum(r["model_eligible"] == "true" for r in sites),
        TASK: audit_task(list(frozen.values()), sequences, groups, predictions),
        HEAT: audit_task(heat, sequences),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--outputs", type=Path, default=Path("outputs"))
    print(json.dumps(audit(parser.parse_args().outputs), sort_keys=True, indent=2))
