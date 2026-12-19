"""Recheck public-only retrospective predictions and one fixed output average."""

import argparse
import csv
import hashlib
import json
import math
from collections import Counter, defaultdict
from pathlib import Path
from statistics import fmean

from verify_dataset import verify

HALF = "conditions_esm35_half"
IDENTITY = ("task_id", "domain", "unit", "label_kind", "construct_id", "study_id", "family_id")
BASELINES = {"constant", "conditions", "physchem", "esm35", "esm150"}


def _csv(path):
    with path.open(newline="", encoding="utf-8-sig") as handle:
        return list(csv.DictReader(handle))


def _check(path, expected):
    if hashlib.sha256(path.read_bytes()).hexdigest() != expected:
        raise ValueError(f"Digest mismatch for {path.name}")


def _candidates(tables):
    grades = {r["construct_id"]: r["sequence_status"] for r in tables["constructs"]}
    if any(r["redistribution"] != "reviewed" for r in tables["observations"]):
        raise ValueError("Unreviewed observation in public release")
    rows = {
        r["observation_id"]: r
        for r in tables["observations"]
        if r["candidate_status"] == "direct_full_sequence_candidate"
    }
    for r in rows.values():
        if (
            r["evidence_role"] != "direct"
            or r["duplicate_of"]
            or grades[r["construct_id"]] not in {"verified_complete", "verified_reconstructed"}
        ):
            raise ValueError("Incorrect candidate evidence")
    return rows


def _members(candidates, manifest, folds):
    declared = {(f["task_id"], f["protocol"], f["fold_id"]): f for f in folds}
    if len(declared) != len(folds) or not any(f[1] == "joint_strict" for f in declared):
        raise ValueError("Repeated folds or absent strict evaluation")
    counts = defaultdict(Counter)
    expected = {}
    for r in manifest:
        oid = r["observation_id"]
        if oid not in candidates:
            continue
        label = candidates[oid]
        key = label["task_id"], r["protocol"], r["fold_id"]
        if key not in declared:
            continue
        counts[key][r["assignment"]] += 1
        if declared[key]["status"] != "scored" or r["assignment"] != "test":
            continue
        if (
            r["partition"] != "development"
            or r["scorable"] != "true"
            or r["construct_id"] != label["construct_id"]
            or not r["group_id"]
        ):
            raise ValueError("Invalid test membership")
        token = r["protocol"], oid
        if token in expected:
            raise ValueError("Repeated test observation")
        expected[token] = r
    for key, f in declared.items():
        if counts[key]["train"] != f["training_rows"] or counts[key]["test"] != f["held_rows"]:
            raise ValueError("Training/test size mismatch")
    return expected


def _number(value):
    if value == "":
        return None
    v = float(value)
    if not math.isfinite(v):
        raise ValueError("Nonfinite input")
    return v


def _pair(predictions, candidates, expected, models):
    """Refuse identity, membership, label, or model mismatches before averaging."""
    paired = defaultdict(dict)
    for row in predictions:
        protocol, oid, model = row["protocol"], row["observation_id"], row["model"]
        token = protocol, oid
        fold = expected.get(token)
        if fold is None or any(row[k] != fold[k] for k in ("fold_id", "group_id")):
            raise ValueError("Outside the recorded test fold")
        label = candidates[oid]
        if any(row[k] != label[k] for k in IDENTITY) or row["cohort"] != "matched":
            raise ValueError("Wrong observation identity or cohort")
        bounds = tuple(_number(row[k]) for k in ("lower", "upper"))
        if bounds != _bounds(label):
            raise ValueError("Label mismatch")
        value = _number(row["prediction"])
        if value is None or model in paired[token]:
            raise ValueError("Missing or repeated prediction")
        paired[token][model] = value
    if paired.keys() != expected.keys():
        raise ValueError("Missing test observations")
    for (protocol, oid), values in paired.items():
        key = candidates[oid]["task_id"], protocol
        if values.keys() != models[key] or not BASELINES <= values.keys() or HALF in values:
            raise ValueError("Unmatched model coverage")
        values[HALF] = fmean((values["conditions"], values["esm35"]))
    return paired


def _bounds(label):
    if label["label_kind"] == "point":
        return (_number(label["value"]),) * 2
    return _number(label["lower"]), _number(label["upper"])


def _summarize(candidates, estimates, test_folds):
    errors = defaultdict(lambda: defaultdict(list))
    for oid, values in estimates.items():
        label = candidates[oid]
        lo, hi = _bounds(label)
        if (lo is None and hi is None) or (lo is not None and hi is not None and lo > hi):
            raise ValueError("Unusable label bounds")
        for model, value in values.items():
            loss = max(
                0.0, lo - value if lo is not None else 0, value - hi if hi is not None else 0
            )
            errors[model][label["study_id"]].append(loss)
    return {
        "observations": len(estimates),
        "studies": len(errors["conditions"]),
        "constructs": len({candidates[i]["construct_id"] for i in estimates}),
        "folds": len(test_folds),
        "study_macro_interval_mae_pp": {
            m: fmean(fmean(v) for v in studies.values()) for m, studies in errors.items()
        },
    }


def run_audit(outputs: Path) -> dict:
    public = outputs / "alkaliprotein/release-v0.6.2"
    training = outputs / "alkali-mac-training"
    views = training / "views"
    run = training / "ephod-training/endpoint-round-2-public"
    meta = json.loads((run / "metrics.json").read_text())
    boundary = meta["public_evaluation_boundary"]
    if (
        meta["training_population"] != "redistribution_reviewed_public"
        or json.loads((public / "manifest.json").read_text())["scope"] != "redistribution_reviewed"
    ):
        raise ValueError("Expected reviewed public population")
    _check(public / "manifest.json", boundary["snapshot_manifest_sha256"])
    _check(run / "heldout_predictions.csv", meta["heldout_predictions_sha256"])
    _check(views / "views_manifest.json", meta["views_manifest_sha256"])
    split_hash = json.loads((views / "views_manifest.json").read_text())["tables"][
        "split_manifest.csv"
    ]["sha256"]
    _check(views / "split_manifest.csv", split_hash)
    tables = verify(public)
    candidates = _candidates(tables)
    if meta["training_redistribution_status"] != {"reviewed": len(candidates)} or boundary[
        "published_direct_candidate_rows"
    ] != len(candidates):
        raise ValueError("Public cohort size mismatch")
    expected = _members(candidates, _csv(views / "split_manifest.csv"), meta["folds"])
    models = defaultdict(set)
    for row in meta["metrics"]:
        models[row["task_id"], row["protocol"]].add(row["model"])
    predictions = _csv(run / "heldout_predictions.csv")
    paired = _pair(predictions, candidates, expected, models)
    performance = {}
    for task, protocol in sorted(models):
        estimates = {
            oid: vals
            for (p, oid), vals in paired.items()
            if p == protocol and candidates[oid]["task_id"] == task
        }
        folds = defaultdict(set)
        for oid in estimates:
            folds[expected[protocol, oid]["fold_id"]].add(oid)
        if protocol in {"leave_family_out", "leave_study_out"}:
            # Public and internal fold IDs differ. Compare membership sets directly.
            released = defaultdict(set)
            for r in tables["development_folds"]:
                if (
                    r["protocol"] == protocol
                    and r["assignment"] == "test"
                    and r["scorable"] == "true"
                    and candidates[r["observation_id"]]["task_id"] == task
                ):
                    released[r["fold_id"]].add(r["observation_id"])
            if Counter(map(frozenset, folds.values())) != Counter(
                map(frozenset, released.values())
            ):
                raise ValueError("Release and retrospective test folds differ")
        performance.setdefault(task, {})[protocol] = _summarize(candidates, estimates, folds)
    for row in meta["metrics"]:
        panel = performance[row["task_id"]][row["protocol"]]
        score = panel["study_macro_interval_mae_pp"][row["model"]]
        reference = row["research"]["macro"]["interval_distance_mae"]["value"]
        if panel["folds"] != row["validation_folds"] or not math.isclose(
            score, reference, abs_tol=1e-10
        ):
            raise ValueError("Archived metric mismatch")
    strict = Counter(f["status"] for f in meta["folds"] if f["protocol"] == "joint_strict")
    return {
        "checks": {
            "snapshot_manifest_sha256": boundary["snapshot_manifest_sha256"],
            "heldout_predictions_sha256": meta["heldout_predictions_sha256"],
            "split_manifest_sha256": split_hash,
            "reviewed_candidates": len(candidates),
            "predictions_checked": len(predictions),
            "distinct_test_observations": len({oid for _, oid in paired}),
            "scored_joint_strict_folds": strict["scored"],
            "joint_strict_fold_status": dict(strict),
        },
        "scope": "Historical development folds only. The fixed half-average combines endpoint "
        "predictions before interval error evaluation. No mechanism weights or new training.",
        "performance": performance,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--outputs", type=Path, default=Path("outputs"))
    print(json.dumps(run_audit(parser.parse_args().outputs), indent=2, allow_nan=False))
