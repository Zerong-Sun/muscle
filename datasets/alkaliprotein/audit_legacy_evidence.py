"""Reconcile historical observations and recheck archived predictions, without inference."""

import argparse
import csv
import json
import math
from collections import defaultdict
from pathlib import Path
from statistics import mean

import pyarrow.parquet as pq

TRAINING = "alkali-db-v0.1/training.parquet"
OBSERVATIONS = "alkaliprotein/local-v0.6.2-sequence-review/observations.csv"
PANELS = {
    "ch1_bli": ("synthetic_tpr", "bli_binding_response"),
    "protein_a_dbc": ("Protein A", "column_dbc10"),
    "protein_a_spr": ("Protein A", "spr_binding_response"),
}
PROTOCOLS = {
    "bli_ch1_grouped": "ch1_bli",
    "protein_a_dbc_leave_source_family_out": "protein_a_dbc",
    "protein_a_dbc_leave_vendor_out": "protein_a_dbc",
    "spr_grouped_within_study": "protein_a_spr",
}
ARCHIVES = {
    "v01_8m": "alkali-score-v0.1/runs/benchmark/predictions.csv",
    "v01_35m": "alkali-score-v0.1/runs/benchmark_35m/predictions.csv",
    "v05": "alkali-score-v0.5/runs/structure/predictions.csv",
}


def read_csv(path):
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle))


def reconcile(rows, current):
    """Require exactly one matching observation per historical measurement."""
    legacy = {r["measurement_id"]: r for r in rows}
    if len(legacy) != len(rows) or not rows or not all(legacy):
        raise ValueError("Missing or duplicate legacy measurement IDs")
    matched = {}
    for row in current:
        key = row["local_id"]
        if key not in legacy:
            continue
        old = legacy[key]
        if (
            key in matched
            or row["study_id"] != old["source_family"]
            or row["task_id"] != old["endpoint"]
            or (row["unit"], old["label_type"]) != ("percent", "retention_pct")
            or float(row["value"]) != old["label_value"]
        ):
            raise ValueError("Ambiguous link or changed observation")
        matched[key] = row
    if len(matched) != len(legacy):
        raise ValueError("Not all historical observations have a link")
    return matched


def recheck_predictions(rows, panels, assignments=None):
    """Each method must cover a panel once with the same fold assignments."""
    if assignments is None:
        assignments = {}
    groups = defaultdict(dict)
    for row in rows:
        protocol = row["protocol"]
        if protocol not in PROTOCOLS:
            continue
        panel = panels[PROTOCOLS[protocol]]
        key, fold = row["measurement_id"], row["fold"]
        old = panel.get(key)
        group = groups[protocol, row["method"]]
        if not old or key in group or not fold:
            raise ValueError("Unexpected or duplicate test row")
        seq = old["sequence_sha256"]
        if (
            not seq
            or seq != row["sequence_sha256"]
            or assignments.setdefault((protocol, seq), fold) != fold
        ):
            raise ValueError("Inconsistent sequence identity or test fold")
        if float(row["observed_pct"]) != old["label_value"]:
            raise ValueError("Prediction label differs from archived observation")
        error = abs(float(row["predicted_pct"]) - old["label_value"])
        if not math.isfinite(error):
            raise ValueError("Nonfinite prediction")
        group[key] = fold, seq, error

    summary = {}
    for (protocol, method), group in sorted(groups.items()):
        if group.keys() != panels[PROTOCOLS[protocol]].keys():
            raise ValueError("Incomplete test coverage")
        errors = defaultdict(list)
        for fold, seq, error in group.values():
            errors[fold, seq].append(error)
        folds = defaultdict(list)
        for (fold, _), values in errors.items():
            folds[fold].append(mean(values))
        scores = [mean(values) for values in folds.values()]
        summary.setdefault(protocol, {})[method] = {
            "rows": len(group),
            "folds": len(scores),
            "mae_pp": mean(scores),
            "worst_fold_mae_pp": max(scores),
        }
    if not summary:
        raise ValueError("No supported evaluation protocols")
    return summary


def run_audit(outputs: Path) -> dict:
    columns = [
        "measurement_id",
        "scaffold_family",
        "source_family",
        "endpoint",
        "label_type",
        "label_value",
        "sequence_sha256",
    ]
    rows = pq.read_table(outputs / TRAINING, columns=columns).to_pylist()
    current = read_csv(outputs / OBSERVATIONS)
    matched = reconcile(rows, current)
    assignments = {}
    panels = {
        name: {
            r["measurement_id"]: r
            for r in rows
            if (r["scaffold_family"], r["endpoint"]) == identity
        }
        for name, identity in PANELS.items()
    }
    chains = {k: {r["sequence_sha256"] for r in p.values()} for k, p in panels.items()}
    parent_rows = sum(
        bool(matched[key]["parent_id"].strip())
        for name in ("protein_a_dbc", "protein_a_spr")
        for key in panels[name]
    )
    return {
        "snapshot_rows": len(current),
        "legacy_rows": len(rows),
        "identical_links": len(matched),
        "additional_observations": len(rows) - len(matched),
        "panels": {
            k: {
                "rows": len(p),
                "unique_chains": len(chains[k]),
                "studies": len({r["source_family"] for r in p.values()}),
            }
            for k, p in panels.items()
        },
        "protein_a_dbc_spr_shared_chains": len(chains["protein_a_dbc"] & chains["protein_a_spr"]),
        "protein_a_rows_with_parent_id": parent_rows,
        "protein_a_verified_native_engineered_pairs": None if parent_rows else 0,
        "pair_scope": "Requires parent links and independently verified natural/control status. "
        "Before/after measurements alone do not establish lineage.",
        "metric": "Archived test MAE in percentage points, averaged by chain then by fold. "
        "These runs predate M1–M4.",
        "predictions": {
            k: recheck_predictions(read_csv(outputs / path), panels, assignments)
            for k, path in ARCHIVES.items()
        },
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--outputs", type=Path, default=Path("outputs"))
    print(json.dumps(run_audit(parser.parse_args().outputs), indent=2, ensure_ascii=False))
