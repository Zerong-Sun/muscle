"""Recheck the existing retrospective endpoint predictions. No model execution."""

import argparse
import csv
import hashlib
import json
import math
import sqlite3
from collections import Counter, defaultdict
from contextlib import closing
from itertools import product
from pathlib import Path
from statistics import fmean

ENZYME = "enzyme_residual_activity_after_alkali"
STRICT = "joint_strict"
FAMILIES = (
    "industrial_kappa_affinity",
    "industrial_protein_a_affinity",
    "synthetic_tpr_ch1_affinity",
)
IDENTITY = ("task_id", "domain", "unit", "study_id", "construct_id", "family_id", "label_kind")
ISOLATION = (
    "source_id",
    "study_id",
    "family_id",
    "construct_id",
    "exact_chain_group",
    "homology_group_40",
    "joint_group_40",
)


def _verify_files(study):
    run = study / "endpoint-round-2"
    meta = json.loads((run / "metrics.json").read_text())
    paths = {
        "heldout_predictions_sha256": run / "heldout_predictions.csv",
        "frozen_models_sha256": run / "frozen_endpoint_models.json",
        "views_manifest_sha256": study.parent / "views/views_manifest.json",
        "auxiliary_manifest_sha256": study / "transfer-features/feature_manifest.json",
    }
    checked = {}
    for key, path in paths.items():
        digest = hashlib.sha256(path.read_bytes()).hexdigest()
        if digest != meta[key]:
            raise ValueError(f"SHA-256 mismatch for {path.name}")
        checked[key] = digest
    return checked


def _inventory(db):
    def counts(predicate, *params):
        return dict(
            db.execute(
                f"""
            SELECT count(*) observations, count(distinct construct_id) constructs,
                count(distinct study_id) studies, count(distinct exact_chain_group) chain_groups,
                count(distinct joint_group_40) joint_groups, sum(model_eligible) eligible
            FROM evidence_views WHERE {predicate}
        """,
                params,
            ).fetchone()
        )

    inventory = counts("1")
    inventory["a_layer"] = counts("evidence_layer='A'")
    inventory["ligand_families"] = {family: counts("family_id=?", family) for family in FAMILIES}
    inventory["partitions"] = dict(
        db.execute("SELECT partition, count(*) FROM splits GROUP BY partition")
    )
    if db.execute("""
        SELECT 1 FROM evidence_views WHERE model_eligible != coalesce(evidence_layer='A',0)
    """).fetchone():
        raise ValueError("A layer and frozen eligibility disagree")
    return inventory


def verify_snapshot(db, outputs):
    manifest = json.loads((outputs / "alkali-mac-training/views/views_manifest.json").read_text())
    snapshot = outputs / "alkaliprotein/local-v0.6.2-sequence-review"
    digest = hashlib.sha256((snapshot / "manifest.json").read_bytes()).hexdigest()
    if (
        snapshot.name != manifest["snapshot_directory"]
        or digest != manifest["snapshot_manifest_sha256"]
    ):
        raise ValueError("Incorrect frozen source snapshot")
    with (snapshot / "constructs.csv").open(newline="") as handle:
        statuses = {r["construct_id"]: r["sequence_status"] for r in csv.DictReader(handle)}
    actual = {r["observation_id"]: r for r in db.execute("SELECT * FROM frozen_observations")}
    with (snapshot / "observations.csv").open(newline="") as handle:
        for row in csv.DictReader(handle):
            record = actual.pop(row["observation_id"], None)
            if not record or record["sequence_status"] != statuses[row["construct_id"]]:
                raise ValueError("Missing observation or inconsistent sequence evidence")
            for key in (
                *IDENTITY,
                "source_id",
                "exposure_id",
                "readout_id",
                "denominator",
                "evidence_role",
                "candidate_status",
                "value",
                "lower",
                "upper",
            ):
                expected = row[key] or None
                if expected and key in {"value", "lower", "upper"}:
                    expected = float(expected)
                if (record[key] if record[key] != "" else None) != expected:
                    raise ValueError(f"Frozen observation mismatch in {key}")
    if actual:
        raise ValueError("Unexpected frozen observations")
    return digest


def _strict_isolation(db):
    folds = defaultdict(lambda: defaultdict(set))
    for row in db.execute("""
        SELECT m.fold_id, m.assignment, m.group_id, g.* FROM frozen_split_manifest m
        LEFT JOIN frozen_source_groups g USING (observation_id)
        JOIN frozen_labels o USING (observation_id)
        WHERE m.protocol='joint_strict' AND m.identity_threshold_pct=40
        AND (m.fold_id,o.task_id) IN (
            SELECT m.fold_id, o.task_id FROM frozen_split_manifest m
            JOIN frozen_labels o USING (observation_id)
            WHERE m.protocol='joint_strict' AND m.identity_threshold_pct=40
              AND m.assignment='test' AND m.scorable=1
        )
    """):
        if row["group_id"] != row["joint_group_40"] or not all(row[k] for k in ISOLATION):
            raise ValueError("Missing or inconsistent strict group")
        folds[row["fold_id"]][row["assignment"]].update((k, row[k]) for k in ISOLATION)
    for sides in folds.values():
        if not sides["train"] or not sides["test"] or sides["train"] & sides["test"]:
            raise ValueError("Incomplete or overlapping strict fold")
    return len(folds)


def _distance(row, label):
    if any(row[k] != label[k] for k in IDENTITY) or row["group_id"] != label["group_id"]:
        raise ValueError("Held-out identity mismatch")
    bounds = tuple(float(row[k]) if row[k] else None for k in ("lower", "upper"))
    expected = (
        (label["value"],) * 2
        if label["label_kind"] == "point"
        else (label["lower"], label["upper"])
    )
    if bounds != expected or bounds == (None, None):
        raise ValueError("Held-out label mismatch")
    lo, hi = bounds
    if any(x is not None and not math.isfinite(x) for x in bounds) or (
        lo is not None and hi is not None and lo > hi
    ):
        raise ValueError("Invalid held-out bounds")
    p = float(row["prediction"])
    if not math.isfinite(p):
        raise ValueError("Nonfinite prediction")
    return max(0.0, lo - p if lo is not None else 0, p - hi if hi is not None else 0)


def _validate(rows, labels):
    groups = defaultdict(lambda: defaultdict(dict))
    for row in rows:
        key = row["protocol"], row["fold_id"], row["observation_id"]
        if key not in labels:
            raise ValueError("Prediction outside eligible test split")
        cohort = groups[row["task_id"], row["protocol"]][row["model"]]
        if key in cohort:
            raise ValueError("Duplicate held-out prediction")
        cohort[key] = _distance(row, labels[key])
    expected = defaultdict(set)
    for key, label in labels.items():
        expected[label["task_id"], key[0]].add(key)
    for name, keys in expected.items():
        models = groups[name]
        if not {"conditions", "esm35", "esm150", "physchem", "constant"} <= models.keys():
            raise ValueError("Missing comparison models")
        if any(model.keys() != keys for model in models.values()):
            raise ValueError("Mismatched comparison cohorts")
    return groups


def _group_means(values, labels, field):
    buckets = defaultdict(list)
    for key, value in values.items():
        buckets[labels[key][field]].append(value)
    return {group: fmean(data) for group, data in buckets.items()}


def _summary(models, labels):
    members = [labels[k] for k in models["conditions"]]
    points = [k for k in models["conditions"] if labels[k]["label_kind"] == "point"]
    return {
        "observations": len(members),
        "studies": len({r["study_id"] for r in members}),
        "constructs": len({r["construct_id"] for r in members}),
        "groups": len({r["group_id"] for r in members}),
        "label_counts": dict(Counter(r["label_kind"] for r in members)),
        "study_macro_interval_mae_pp": {
            m: fmean(_group_means(values, labels, "study_id").values())
            for m, values in models.items()
        },
        "point_mae_pp": {
            m: fmean(values[k] for k in points) if points else None for m, values in models.items()
        },
    }


def _paired(models, labels):
    deltas = {k: error - models["conditions"][k] for k, error in models["esm35"].items()}
    values = list(_group_means(deltas, labels, "group_id").values())
    n = len(values)
    if not 2 <= n <= 7:
        raise ValueError("Exact small-group bootstrap expects 2 to 7 strict groups")
    # Exact distribution of ordered bootstrap draws. Quantiles use the empirical inverse CDF.
    draws = sorted(fmean(draw) for draw in product(values, repeat=n))
    return {
        "comparison": "esm35 minus conditions",
        "groups": n,
        "wins": sum(delta < 0 for delta in values),
        "delta_pp": fmean(values),
        "exact_bootstrap_95pct_pp": [draws[math.ceil(p * len(draws)) - 1] for p in (0.025, 0.975)],
        "resamples": len(draws),
    }


def run_audit(outputs: Path) -> dict:
    """Return aggregate checks only, using the frozen 40% split and within-family folds."""
    study = outputs / "alkali-mac-training/ephod-training"
    hashes = _verify_files(study)
    uri = (study / "data/training.sqlite").resolve().as_uri() + "?mode=ro"
    with closing(sqlite3.connect(uri, uri=True)) as db:
        db.row_factory = sqlite3.Row
        hashes["snapshot_manifest_sha256"] = verify_snapshot(db, outputs)
        inventory = _inventory(db)
        strict_folds = _strict_isolation(db)
        labels = {
            (r["protocol"], r["fold_id"], r["observation_id"]): r
            for r in db.execute("""
                SELECT m.protocol, m.fold_id, m.group_id, o.observation_id, o.task_id,
                    o.domain, o.unit, o.study_id, o.construct_id, o.family_id,
                    o.label_kind, o.value, o.lower, o.upper
                FROM frozen_split_manifest m JOIN frozen_labels o USING (observation_id)
                WHERE m.assignment='test' AND m.scorable=1 AND m.partition='development'
                    AND (m.identity_threshold_pct=40 OR m.protocol='same_family_new_variant')
                    AND m.protocol IN ('joint_strict','leave_study_out','leave_family_out',
                                        'same_family_new_variant')
            """)
        }
    with (study / "endpoint-round-2/heldout_predictions.csv").open(newline="") as stream:
        groups = _validate(csv.DictReader(stream), labels)
    performance = {}
    for (task, protocol), models in groups.items():
        performance.setdefault(task, {})[protocol] = _summary(models, labels)
    if strict_folds != performance[ENZYME][STRICT]["groups"]:
        raise ValueError("Strict fold count mismatch")
    return {
        "checks": {
            "sha256": hashes,
            "predictions_checked": sum(len(v) for group in groups.values() for v in group.values()),
            "isolated_strict_folds": strict_folds,
        },
        "database": inventory,
        "performance": performance,
        "strict_paired": _paired(groups[ENZYME, STRICT], labels),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--outputs", type=Path, default=Path("outputs"))
    print(json.dumps(run_audit(parser.parse_args().outputs), indent=2, allow_nan=False))
