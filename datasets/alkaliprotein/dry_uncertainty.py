"""Reconcile archived enzyme support and summarize uncertainty without fitting models."""

import json
import math
from collections import Counter
from itertools import product
from pathlib import Path
from statistics import fmean, median

import audit_frozen_performance as frozen
import audit_matched_modalities as views
from mac_training_ood import EXPOSURE, status_for_folds

ROOT = Path(__file__).resolve().parents[2]
MODELS = ("conditions", "esm35")
OLD_MODELS = {"M1": "conditions", "M3_35M": "esm35"}
SUPPORT = ("exact_triplet", "inside_marginal_range", "outside_marginal_range")
WEIGHTS = ("pooled_pp", "study_macro_pp", "group_macro_pp")
PINNED = {
    "views/views_manifest.json": "a598a5ec0055ae8c8eb84c9d38b98a212f2fc2a7449cbceda3287c050bd3b521",
    "diagnostics/ood/ood_retrospective.json": (
        "335b3db64cd036a193221fddb4debab41f4efd49a7b6595723b90facf790fdf6"
    ),
    "diagnostics/ood/support_by_observation.csv": (
        "ece16c974866204b23bfa1952760cf49d5874e7cf2bda9be15d05ceb20f3b30c"
    ),
    "ephod-training/endpoint-round-2/metrics.json": (
        "f45bcf898e669b776aaba225c95e6cb313b73edb9022bbd2c3021af3d277cbd2"
    ),
}


def _folds(labels, assignments, identities, records):
    """Only folds holding this endpoint count. Check actual training and test rows."""
    targets = {row["fold_id"] for row in labels.values()}
    if len(targets) != 5 or records.keys() != targets:
        raise ValueError("Unexpected strict enzyme folds")
    for fold in targets:
        record = records[fold]
        members = views._unique(
            (
                r
                for r in assignments
                if r["fold_id"] == fold
                and r["protocol"] == frozen.STRICT
                and r["identity_threshold_pct"] == "40"
                and r["observation_id"] in labels
            ),
            "observation_id",
        )
        if members.keys() != labels.keys() or record["status"] != "scored":
            raise ValueError("Incomplete fold assignments")
        held = {k for k, v in labels.items() if v["fold_id"] == fold}
        groups = {labels[k]["group_id"] for k in held}
        if (
            len(groups) != 1
            or len(held) != record["held_rows"]
            or len(labels) - len(held) != record["training_rows"]
        ):
            raise ValueError("Training or test count mismatch")
        sides = {"test": set(), "train": set()}
        for k, row in members.items():
            side = "test" if k in held else "train"
            source = identities[k]
            if (
                row["assignment"] != side
                or row["partition"] != "development"
                or row["scorable"] != "true"
                or row["group_id"] != labels[k]["group_id"]
                or source["joint_group_40"] != row["group_id"]
                or row["held_out"] not in groups
                or row["construct_id"] != labels[k]["construct_id"]
                or any(not source[f] for f in frozen.ISOLATION)
            ):
                raise ValueError("Invalid training or test membership")
            sides[side].update((field, source[field]) for field in frozen.ISOLATION)
        if sides["test"] & sides["train"]:
            raise ValueError("Training and test groups overlap")


def _predictions(rows, labels, aliases, cohort):
    predictions = {k: {} for k in MODELS}
    for row in rows:
        if (
            row["task_id"] != frozen.ENZYME
            or row["protocol"] != frozen.STRICT
            or row["cohort"] != cohort
            or row["model"] not in aliases
        ):
            continue
        oid = row["observation_id"]
        values = predictions[aliases[row["model"]]]
        if oid in values or oid not in labels or labels[oid]["fold_id"] != row["fold_id"]:
            raise ValueError("Unknown, repeated or misassigned held-out prediction")
        row.setdefault("domain", "enzyme")
        frozen._distance(row, labels[oid])
        values[oid] = float(row["prediction"])
    if any(m.keys() != labels.keys() for m in predictions.values()):
        raise ValueError("Incomplete historical predictions")
    return predictions


def _read(outputs):
    root = outputs / "alkali-mac-training"
    for path, expected in PINNED.items():
        if views._hash(root / path) != expected:
            raise ValueError(f"Unexpected archive digest for {path}")
    v, ood = root / "views", root / "diagnostics/ood"
    run = root / "ephod-training/endpoint-round-2"
    manifest = json.loads((v / "views_manifest.json").read_text())
    meta = json.loads((run / "metrics.json").read_text())
    evidence = json.loads((ood / "ood_retrospective.json").read_text())
    if (
        meta["views_manifest_sha256"] != PINNED["views/views_manifest.json"]
        or evidence["views_manifest_sha256"] != meta["views_manifest_sha256"]
        or tuple(evidence["condition_support_fields"]) != tuple(EXPOSURE)
    ):
        raise ValueError("Historical views differ")

    def table(name):
        return views._rows(v / name, manifest["tables"][name]["sha256"])

    labels = views._labels(v, manifest)
    if len(labels) != 62 or len({r["group_id"] for r in labels.values()}) != 5:
        raise ValueError("Unexpected strict historical cohort")
    records = views._unique(
        (
            r
            for r in meta["folds"]
            if r["protocol"] == frozen.STRICT and r["task_id"] == frozen.ENZYME
        ),
        "fold_id",
    )
    identities = views._unique(table("source_groups.csv"), "observation_id")
    assignments = list(table("split_manifest.csv"))
    _folds(labels, assignments, identities, records)
    ids = {r["construct_id"] for r in labels.values()}
    chains = {
        r["construct_id"]: json.loads(r["chains_json"])
        for r in table("constructs.csv")
        if r["construct_id"] in ids
    }
    # Replay the archived matching rule on the original folds, including nearest-chain fields.
    archived = views._unique(views._rows(ood / "support_by_observation.csv"), "observation_id")
    if archived.keys() != labels.keys():
        raise ValueError("Support cohort differs")
    for row in status_for_folds(labels, chains, assignments):
        stored = archived[row["observation_id"]]
        if stored != {key: "" if v is None else str(v) for key, v in row.items()}:
            raise ValueError("Archived support differs from training fold")
        labels[row["observation_id"]].update(
            exposure_support=row["exposure_support"], sequence_support=row["sequence_support"]
        )
    if {v["exposure_support"] for v in labels.values()} != set(SUPPORT):
        raise ValueError("Unexpected support categories")
    predictions = _predictions(
        views._rows(run / "heldout_predictions.csv", meta["heldout_predictions_sha256"]),
        labels,
        {name: name for name in MODELS},
        "matched",
    )
    old = _predictions(
        views._rows(
            root / "baselines/development_predictions.csv",
            evidence["prediction_table_sha256"]["baselines"],
        ),
        labels,
        OLD_MODELS,
        "matched_esm2",
    )
    if any(abs(old[k][i] - predictions[k][i]) > 1e-10 for k in MODELS for i in labels):
        raise ValueError("Historical prediction versions differ")
    return labels, predictions, evidence, manifest["prospective_blind_labels"]


def _bounds(prediction, label):
    """Smallest and largest absolute error compatible with this recorded observation."""
    kind = label["label_kind"]
    if kind == "point":
        lo = hi = label["value"]
    elif kind == "interval":
        lo, hi = label["lower"], label["upper"]
    elif kind == "right_censored" and label["upper"] is None:
        lo, hi = label["lower"], math.inf
    else:
        raise ValueError("Unexpected label")
    if (
        lo is None
        or hi is None
        or not math.isfinite(lo)
        or not math.isfinite(prediction)
        or (kind != "right_censored" and not math.isfinite(hi))
        or hi < lo
    ):
        raise ValueError("Invalid error bounds")
    return max(0.0, lo - prediction, prediction - hi), max(
        abs(lo - prediction), abs(hi - prediction)
    )


def _threshold(bounds):
    """Strict less-than comparison. Exact errors of 20 pp do not pass."""
    certain = sum(hi < 20 for lo, hi in bounds)
    excluded = sum(lo >= 20 for lo, hi in bounds)
    return dict(certain=certain, uncertain=len(bounds) - certain - excluded, excluded=excluded)


def _means(values, labels):
    return dict(
        pooled_pp=fmean(values.values()),
        study_macro_pp=fmean(frozen._group_means(values, labels, "study_id").values()),
        group_macro_pp=fmean(frozen._group_means(values, labels, "group_id").values()),
    )


def _summary(labels, losses, selected):
    studies = {labels[k]["study_id"] for k in selected}
    groups = {labels[k]["group_id"] for k in selected}
    widths = [
        labels[k]["upper"] - labels[k]["lower"]
        for k in selected
        if labels[k]["label_kind"] == "interval"
    ]
    models = {}
    for model in MODELS:
        subset = {k: losses[model][k] for k in selected}
        models[model] = {
            **_means({k: v[0] for k, v in subset.items()}, labels),
            "absolute_error_lt_20": _threshold(list(subset.values())),
            "point_only_pp": (
                fmean(v[0] for k, v in subset.items() if labels[k]["label_kind"] == "point")
                if any(labels[k]["label_kind"] == "point" for k in selected)
                else None
            ),
        }
    return dict(
        rows=len(selected),
        rejected=len(labels) - len(selected),
        coverage=len(selected) / len(labels),
        studies=len(studies),
        groups=len(groups),
        labels=dict(Counter(labels[k]["label_kind"] for k in selected)),
        sequence_support=dict(Counter(labels[k]["sequence_support"] for k in selected)),
        median_interval_width_pp=median(widths) if widths else None,
        models=models,
        esm35_minus_conditions_pp={
            w: models["esm35"][w] - models["conditions"][w] for w in WEIGHTS
        },
    )


def _direction(deltas):
    return dict(
        improved=sum(d < 0 for d in deltas),
        tied=sum(d == 0 for d in deltas),
        worse=sum(d > 0 for d in deltas),
        range_pp=[min(deltas), max(deltas)],
    )


def _cluster_stats(labels, losses):
    """Resample entire strict groups, retaining all their studies and observations."""
    groups = sorted({r["group_id"] for r in labels.values()})
    n = len(groups)
    if not 2 <= n <= 5:
        raise ValueError("Expected 2–5 retrospective groups")
    if any(
        len({labels[k]["group_id"] for k in labels if labels[k]["study_id"] == study}) != 1
        for study in {r["study_id"] for r in labels.values()}
    ):
        raise ValueError("A study spans strict groups")
    deltas = {k: losses["esm35"][k][0] - losses["conditions"][k][0] for k in labels}
    differences = []
    for g in groups:
        vals = {k: deltas[k] for k in labels if labels[k]["group_id"] == g}
        studies = frozen._group_means(vals, labels, "study_id")
        differences.append(
            dict(
                pooled_pp=(sum(vals.values()), len(vals)),
                study_macro_pp=(sum(studies.values()), len(studies)),
                group_macro_pp=(fmean(vals.values()), 1),
            )
        )
    out = {}
    for w in WEIGHTS:

        def estimate(indices, w=w):
            entries = [differences[i][w] for i in indices]
            return math.fsum(a for a, _ in entries) / sum(b for _, b in entries)

        omitted = [estimate(k for k in range(n) if k != j) for j in range(n)]
        draws = sorted(estimate(draw) for draw in product(range(n), repeat=n))
        out[w] = dict(
            delta_pp=estimate(range(n)),
            groups=_direction([estimate([k]) for k in range(n)]),
            omit_one_group=_direction(omitted),
            resamples=len(draws),
            all_group_draws=_direction(draws),
            draw_percentiles_pp=[draws[math.ceil(q * len(draws)) - 1] for q in (0.025, 0.5, 0.975)],
        )
    return out


def _calibration(groups, unbounded, prospective):
    """Rank feasibility only. Historical held-out rows are not calibration cases."""

    def rank(n):
        return (9 * (n + 1) + 9) // 10

    def minimum(bad):
        n = 1
        while rank(n) > n - bad:
            n += 1
        return n

    return dict(
        status="no_independent_calibration",
        prospective_blind_labels=prospective,
        target_coverage=0.9,
        historical_groups=groups,
        finite_historical_groups=groups - unbounded,
        hypothetical_order_statistic=rank(groups),
        min_groups_if_finite=minimum(0),
        min_groups_with_observed_unbounded_count=minimum(unbounded),
        radius_pp=None,
    )


def _missing(labels):
    rows = list(labels.values())
    fields = [*EXPOSURE, "exposure_alkali", "exposure_alkali_molar", "exposure_cycles"]
    missing = {name: sum(not row[name] for row in rows) for name in fields}
    for key, names in (
        ("exposure_metadata_json", ("buffer", "challenge_type")),
        ("readout_protocol_json", ("ph", "temperature_c", "substrate", "buffer")),
    ):
        details = [json.loads(row[key]) for row in rows]
        for name in names:
            missing[key.removesuffix("_json") + "." + name] = sum(
                row.get(name) in (None, "") for row in details
            )
    return missing


def run_audit(outputs: Path) -> dict:
    labels, predictions, evidence, prospective = _read(outputs)
    losses = {m: {k: _bounds(predictions[m][k], v) for k, v in labels.items()} for m in MODELS}
    overall = _summary(labels, losses, list(labels))
    by_support = {
        kind: _summary(
            labels, losses, [k for k, row in labels.items() if row["exposure_support"] == kind]
        )
        for kind in SUPPORT
    }
    for key, panel in {"overall": overall, **by_support}.items():
        src = evidence["overall"] if key == "overall" else evidence["exposure_support"][key]
        if panel["rows"] != src["observations"] or panel["labels"] != src["label_kind_counts"]:
            raise ValueError("Support cohort mismatch")
        for old, model in OLD_MODELS.items():
            for key1, key2 in zip(
                WEIGHTS,
                (
                    "pooled_interval_mae_pp",
                    "research_macro_interval_mae_pp",
                    "group_macro_interval_mae_pp",
                ),
                strict=True,
            ):
                if not math.isclose(
                    panel["models"][model][key1],
                    src["models"][old][key2],
                    rel_tol=0,
                    abs_tol=1e-10,
                ):
                    raise ValueError("Archived support metric mismatch")
    accepted = [k for k, v in labels.items() if v["exposure_support"] != SUPPORT[-1]]
    selective = {
        "exact_only": by_support["exact_triplet"],
        "inside_or_exact": _summary(labels, losses, accepted),
        "all": overall,
    }
    grouped = _cluster_stats(labels, losses)
    if any(
        not math.isclose(grouped[w]["delta_pp"], overall["esm35_minus_conditions_pp"][w])
        for w in WEIGHTS
    ):
        raise ValueError("Incorrect resampling denominators")
    unbounded = {
        labels[k]["group_id"] for k, (_, upper) in losses["conditions"].items() if math.isinf(upper)
    }
    return dict(
        status="retrospective_only",
        checks=dict(
            sha256=PINNED.copy(),
            support_rows_replayed=len(labels),
            folds=overall["groups"],
            predictions_per_archive=len(MODELS) * len(labels),
            aliases=OLD_MODELS.copy(),
        ),
        overall=overall,
        by_support=by_support,
        selective=selective,
        group_uncertainty=grouped,
        calibration=_calibration(overall["groups"], len(unbounded), prospective),
        missing_fields=_missing(labels),
        scope=(
            "Minimum interval distances in percentage points. Triplet support uses only pH, "
            "temperature and duration in the actual training fold. Exact does not imply protocol "
            "equivalence. Selective summaries reweight the remaining studies and groups. "
            "For individual absolute error <20, certain requires all compatible outcomes to pass, "
            "excluded means none pass. This is separate from the study-macro performance goal. "
            "Missing fields are structured blanks only. Deltas are ESM35 minus conditions. "
            "All ordered group draws and omitted groups reuse frozen predictions. Empirical "
            "2.5/50/97.5 percentiles describe sensitivity, not independent validation or a "
            "coverage guarantee. Calibration ranks are hypothetical for independent groups."
        ),
    )


if __name__ == "__main__":
    print(json.dumps(run_audit(ROOT / "outputs"), allow_nan=False, indent=2))
