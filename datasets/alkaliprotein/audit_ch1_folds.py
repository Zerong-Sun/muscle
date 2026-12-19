"""Compare archived CH1 BLI predictions only within their original held-out folds."""

import json
import math
from collections import Counter, defaultdict
from hashlib import sha256
from pathlib import Path
from statistics import fmean

import numpy as np
from audit_aggregation import CODES, RELEASE, ROOT, _metrics, _panels, score_construct
from audit_legacy_evidence import read_csv
from verify_dataset import require, verify

FAMILY = "synthetic_tpr_ch1_affinity"
PROTOCOL = "bli_ch1_grouped"
ARCHIVES = {
    "benchmark": ("8m", "982fe3a050aff23c5b92094cf8e223abf484289403b7c5ff2416eb7f0951d570"),
    "benchmark_35m": ("35m", "567edb3da2f6b67b4bf3e5885b07f073eee2d59f83903ecbb515eb3b80b2c3f9"),
}
DATA = "28004833a9e49dcfb8bdac8e1c90b556cee7d42ed5a295cb69fdb3f8cb0c19cc"
SPLITS = "14b1d2aa7fab0990219887cd8131c787667a155f6fd2884a2fe086438971fc15"


def _check(path, digest):
    require(sha256(path.read_bytes()).hexdigest() == digest, "Unverified archive")


def _membership(rows, keys):
    """A complete partition per fold, and exactly one held-out fold per row."""
    partitions = defaultdict(dict)
    held = {}
    for r in rows:
        if r["protocol"] != PROTOCOL:
            continue
        key, fold = r["measurement_id"], r["fold"]
        require(fold and key in keys and key not in partitions[fold], "Invalid split member")
        part = r["partition"]
        require(part in {"test", "train"}, "Invalid split role")
        partitions[fold][key] = part
        if part == "test":
            require(key not in held, "Repeated held-out row")
            held[key] = fold
    require(held.keys() == keys and set(held.values()) == partitions.keys(), "Missing test row")
    require(all(p.keys() == keys for p in partitions.values()), "Incomplete split")
    return held


def _archive(base, old, held):
    methods = defaultdict(dict)
    for directory, (size, digest) in ARCHIVES.items():
        run = base / "runs" / directory
        _check(run / "predictions.csv", digest)
        info = json.loads((run / "run.json").read_text())
        require(
            info["data_sha256"] == DATA
            and info["splits_sha256"] == SPLITS
            and info["encoder_identity"]["model"] == size,
            "Unexpected archive metadata",
        )
        for r in read_csv(run / "predictions.csv"):
            if r["protocol"] != PROTOCOL:
                continue
            key, name = r["measurement_id"], r["method"]
            if name == "esm_ridge":
                name = "esm_" + size
            require(
                key in old
                and key not in methods[name]
                and held[key] == r["fold"]
                and old[key]["sequence_sha256"] == r["sequence_sha256"]
                and old[key]["source_id"] == r["source_id"]
                and float(old[key]["label_value"]) == float(r["observed_pct"]),
                "Prediction identity, fold or label changed",
            )
            methods[name][key] = float(r["predicted_pct"])
    require(
        len(methods) == 7 and all(p.keys() == old.keys() for p in methods.values()),
        "Incomplete old predictions",
    )
    return methods


def _summarize(y, values, folds, *, retention):
    """Use the same numerical tie convention for both score directions."""
    errors, rates, totals = [], [], Counter()
    y, values, folds = np.asarray(y, float), np.asarray(values, float), np.asarray(folds)
    if y.shape != values.shape or y.shape != folds.shape or y.ndim != 1:
        raise ValueError("Inconsistent panel dimensions")
    for fold in np.unique(folds):
        mask = folds == fold
        truth, pred = y[mask], values[mask]
        m = _metrics(-pred if retention else pred, truth)
        totals.update({k: m[k] for k in ("correct", "tied", "wrong", "total")})
        if m["total"]:
            rates.append(m["half_credit"])
        if retention:
            errors.append(float(np.mean(np.abs(pred - truth))))
    n = totals["total"]
    return dict(
        **totals,
        half_credit=(totals["correct"] + totals["tied"] / 2) / n if n else None,
        fold_macro_half_credit=fmean(rates) if rates else None,
        comparable_folds=len(rates),
        mae_pp=fmean(errors) if errors else None,
    )


def run_audit(outputs: Path) -> dict:
    release = outputs / "alkaliprotein/release-v0.6.2"
    _check(release / "manifest.json", RELEASE)
    tables = verify(release)
    _, y, seqs, molar = next(p for p in _panels(tables) if p[0] == FAMILY)
    public = [
        r
        for r in tables["observations"]
        if r["family_id"] == FAMILY and r["task_id"] == "bli_binding_response"
    ]
    keys = [r["local_id"] for r in public]
    base = outputs / "alkali-score-v0.1"
    _check(base / "data/splits.csv", SPLITS)
    _check(base / "data/train.csv", DATA)
    rows = [
        r
        for r in read_csv(base / "data/train.csv")
        if r["scaffold_family"] == "synthetic_tpr" and r["endpoint"] == "bli_binding_response"
    ]
    old = {r["measurement_id"]: r for r in rows}
    matches = sum(
        key in old
        and old[key]["source_family"] == r["study_id"]
        and old[key]["label_type"] == "retention_pct"
        and float(old[key]["label_value"]) == float(r["value"]) == observed
        and sha256(old[key]["sequence"].encode()).hexdigest()
        == old[key]["sequence_sha256"]
        == sha256(seq.encode()).hexdigest()
        for key, r, observed, seq in zip(keys, public, y, seqs, strict=True)
    )
    result = dict(rows=len(keys), legacy_rows=len(rows), identical_links=matches)
    if len(rows) != 16 or len(old) != 16 or set(keys) != old.keys() or matches != 16:
        return dict(**result, status="identity_mismatch")
    held = _membership(read_csv(base / "data/splits.csv"), old.keys())
    folds = [held[k] for k in keys]
    sizes = sorted(Counter(folds).values())
    require(sizes == [3, 3, 3, 3, 4], "Unexpected grouped folds")
    predictions = _archive(base, old, held)
    methods = {
        name: _summarize(y, [p[k] for k in keys], folds, retention=True)
        for name, p in predictions.items()
    }
    # Fixed controls reproduce the nominal sensitivity case. No fitted weights.
    exposure = {"ph": 14 + math.log10(molar), "alkali": "sodium_hydroxide"}
    reports = [score_construct(s, exposure=exposure) for s in seqs]
    x = np.array(
        [
            [
                r["modules"][c]["protein_score"]
                if r["chemical_prior"]["module_coverage"][c]
                else None
                for c in CODES
            ]
            for r in reports
        ],
        float,
    )
    controls = {
        "simple_count": [s.count("N") for s in seqs],
        "max": [r["chemical_prior"]["score"] for r in reports],
        "equal": x.mean(axis=1),
    }
    for name, p in controls.items():
        methods[name] = (
            _summarize(y, p, folds, retention=False)
            if np.isfinite(np.asarray(p, float)).all()
            else None
        )
    pairs = sum(math.comb(n, 2) for n in sizes)
    return dict(
        **result,
        status="retrospective_reference_chains_only",
        folds=len(sizes),
        fold_sizes=sizes,
        studies=len({r["study_id"] for r in public}),
        lineages=len({r["lineage_key"] for r in rows}),
        within_fold_pairs=pairs,
        excluded_equal_outcomes=pairs - methods["mean"]["total"],
        cross_fold_pairs_excluded=math.comb(len(y), 2) - pairs,
        scenario="nominal_ph_sensitivity",
        nominal_ph=exposure["ph"],
        methods=methods,
    )


if __name__ == "__main__":
    print(json.dumps(run_audit(ROOT / "outputs"), allow_nan=False, indent=2))
