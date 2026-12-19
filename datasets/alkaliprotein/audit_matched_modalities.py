"""Recount archived strict-fold enzyme predictions. No feature extraction or fitting."""

import argparse
import csv
import json
from collections import Counter
from hashlib import sha256
from pathlib import Path
from statistics import fmean

from audit_frozen_performance import ENZYME, STRICT, _distance, _group_means

FEATURES = {"M1": "conditions", "M2_sequence_only": "sequence_only", "M2": "conditions_sequence"}
SEQUENCE = "matched_esm2"
STRUCTURE = "matched_structure"
RUNS = {"35m": "comparison-esm2-35m", "150m": "comparison"}


def _hash(path):
    with path.open("rb") as handle:
        digest = sha256()
        for block in iter(lambda: handle.read(65536), b""):
            digest.update(block)
    return digest.hexdigest()


def _rows(path, expected=None):
    if expected and _hash(path) != expected:
        raise ValueError(f"Checksum mismatch for {path.name}")
    with path.open(newline="", encoding="utf-8") as stream:
        yield from csv.DictReader(stream)


def _unique(rows, field):
    result = {}
    for r in rows:
        if not r[field] or r[field] in result:
            raise ValueError(f"Missing or duplicate {field}")
        result[r[field]] = r
    return result


def _labels(views, manifest):
    def table(name):
        return _rows(views / name, manifest["tables"][name]["sha256"])

    eligible = _unique(
        (
            r
            for r in table("observations.csv")
            if r["task_id"] == ENZYME and r["model_eligible"] == "true"
        ),
        "observation_id",
    )
    labels = {}
    for row in table("split_manifest.csv"):
        if not (
            row["protocol"] == STRICT
            and row["identity_threshold_pct"] == "40"
            and row["assignment"] == "test"
            and row["scorable"] == "true"
            and row["observation_id"] in eligible
        ):
            continue
        key = row["observation_id"]
        label = eligible[key].copy()
        if (
            key in labels
            or row["partition"] != "development"
            or row["construct_id"] != label["construct_id"]
            or row["held_out"] != row["group_id"]
        ):
            raise ValueError("Invalid strict test membership")
        for field in ("lower", "upper", "value"):
            label[field] = float(label[field]) if label[field] else None
        labels[key] = label | {"fold_id": row["fold_id"], "group_id": row["group_id"]}
    if not eligible or eligible.keys() != labels.keys():
        raise ValueError("Missing strict test observations")
    return labels


def _provenance(meta, size, root, pilot, source_hash, views_hash):
    # The static model dictionary calls M3 150M even in the 35M replay.
    blocks = meta["model_cache_provenance"]
    if meta["identity_threshold_pct"] != 40 or meta["views_manifest_sha256"] != views_hash:
        raise ValueError("Mismatched frozen views")
    files = [root / "embeddings" / f"esm2_{size}.npz"] + [
        pilot / f"structure_{name}.npz" for name in ("quality", "source", "geometry")
    ]
    hashes = {p.name: _hash(p) for p in files}
    for model, n in (("M3", 1), ("M7", 3), ("M8", 4)):
        for i, (block, path) in enumerate(zip(blocks[model], files[:n], strict=True)):
            m = block["cache"]
            if Path(block["file"]).name != path.name or m["npz_sha256"] != hashes[path.name]:
                raise ValueError("Unverified modality cache")
            if not i and m["model"] != size:
                raise ValueError("Incorrect backbone label")
            if i and m["provenance"]["source_manifest_sha256"] != source_hash:
                raise ValueError("Mismatched structure coverage manifest")


def _errors(rows, labels, covered):
    models = {}
    for cohort, wanted in (
        (SEQUENCE, [*FEATURES, "M3"]),
        (STRUCTURE, [*FEATURES, "M3", "M7", "M8"]),
    ):
        models[cohort] = {name: {} for name in wanted}
    for row in rows:
        if row["protocol"] != STRICT or row["task_id"] != ENZYME:
            continue
        cohort, model, key = row["cohort"], row["model"], row["observation_id"]
        if model not in models.get(cohort, {}):
            continue
        errors = models[cohort][model]
        if key in errors or key not in labels or row["fold_id"] != labels[key]["fold_id"]:
            raise ValueError("Duplicate or misassigned prediction")
        errors[key] = _distance(row | {"domain": "enzyme"}, labels[key])
    for cohort, expected in ((SEQUENCE, labels.keys()), (STRUCTURE, covered)):
        if any(errors.keys() != expected for errors in models[cohort].values()):
            raise ValueError("Different test observations across modalities")
    return models


def _check_folds(folds, labels, matched):
    """Compare archived training and test counts with each leave-group-out split."""
    for cohort, members in ((SEQUENCE, labels), (STRUCTURE, matched)):
        records = _unique(
            (
                f
                for f in folds
                if f["protocol"] == STRICT and f["task_id"] == ENZYME and f["cohort"] == cohort
            ),
            "fold_id",
        )
        if records.keys() != {v["fold_id"] for v in labels.values()}:
            raise ValueError("Missing or unexpected strict fold")
        for fold, record in records.items():
            all_held = [v for v in labels.values() if v["fold_id"] == fold]
            train = [v for v in members.values() if v["fold_id"] != fold]
            held = len(members) - len(train)
            if (
                {v["group_id"] for v in all_held} != {record["held_out"]}
                or record["held_out"] in {v["group_id"] for v in train}
                or record["train_coverage"] != [len(train), len(labels) - len(all_held)]
                or record["held_coverage"] != [held, len(all_held)]
                or record["train_groups"] != len({v["group_id"] for v in train})
                or record["train_studies"] != len({v["study_id"] for v in train})
                or record["status"] != ("scored" if held else "held_rows_uncovered")
            ):
                raise ValueError("Unexpected training or held-out coverage")


def _summary(models, labels):
    studies, groups = {}, {}
    for name, values in models.items():
        studies[name] = _group_means(values, labels, "study_id")
        groups[name] = _group_means(values, labels, "group_id")
    summary = {
        "study_macro_mae_pp": {k: fmean(v.values()) for k, v in studies.items()},
        "group_macro_mae_pp": {k: fmean(v.values()) for k, v in groups.items()},
        "worst_study_mae_pp": {k: max(v.values()) for k, v in studies.items()},
        "paired": {},
    }
    for key, values in groups.items():
        if key == "conditions":
            continue
        reference = key.split("_")[0] if "_" in key and key.startswith("esm") else "conditions"
        deltas = [value - groups[reference][g] for g, value in values.items()]
        # Omit each held-out group from the summary only, with no model refitting.
        loo = (
            [fmean(deltas[:i] + deltas[i + 1 :]) for i in range(len(deltas))]
            if len(deltas) > 1
            else []
        )
        summary["paired"][key] = {
            "reference": reference,
            "group_delta_pp": fmean(deltas),
            "groups_improved": sum(v < 0 for v in deltas),
            "groups_tied": sum(v == 0 for v in deltas),
            "groups": len(deltas),
            "omit_one_group_delta_range_pp": [min(loo), max(loo)] if loo else None,
        }
    return summary


def _slice_summary(models, labels):
    return _summary(
        {name: {k: values[k] for k in labels} for name, values in models.items()}, labels
    )


def run_audit(outputs: Path) -> dict:
    root = outputs / "alkali-mac-training"
    pilot = root / "structure-qc/formal-pilot"
    views = root / "views/views_manifest.json"
    manifest = json.loads(views.read_text())
    labels = _labels(views.parent, manifest)
    src = pilot / "structure_feature_sources.csv"
    geometry = _unique((r for r in _rows(src) if r["role"] == "geometry_available"), "construct_id")
    sources = {k: v["source"] for k, v in geometry.items()}
    matched = {k: v for k, v in labels.items() if v["construct_id"] in sources}
    missing = {k: v for k, v in labels.items() if k not in matched}
    all_models = {SEQUENCE: {}, STRUCTURE: {}}
    hashes = {}
    for size, name in RUNS.items():
        meta = json.loads((pilot / name / "development_metrics.json").read_text())
        _provenance(meta, size, root, pilot, _hash(src), _hash(views))
        _check_folds(meta["folds"], labels, matched)
        hashes[size] = meta["prediction_table_sha256"]
        rows = _rows(pilot / name / "development_predictions.csv", hashes[size])
        errors = _errors(rows, labels, matched.keys())
        for cohort, models in errors.items():
            for key, values in models.items():
                alias = (
                    FEATURES
                    | {"M3": f"esm{size}", "M7": f"esm{size}_quality", "M8": f"esm{size}_geometry"}
                )[key]
                if all_models[cohort].setdefault(alias, values) != values:
                    raise ValueError("Baseline changed between replays")
    full, subset = all_models[SEQUENCE], all_models[STRUCTURE]
    fallback = dict(full)
    for size in RUNS:
        backbone = f"esm{size}"
        for extra in ("quality", "geometry"):
            key = f"{backbone}_{extra}"
            fallback[key] = full[backbone] | subset[key]

    def coverage(rows):
        return {
            k: len({v[k] for v in rows.values()}) for k in ("study_id", "construct_id", "group_id")
        } | {
            "rows": len(rows),
            "label_kinds": dict(Counter(v["label_kind"] for v in rows.values())),
        }

    return {
        "endpoint": ENZYME,
        "protocol": STRICT,
        "identity_threshold_pct": 40,
        "prediction_sha256": hashes,
        "coverage": {
            "full": coverage(labels),
            "matched": coverage(matched),
            "missing": coverage(missing),
            "structure_rows": dict(Counter(sources[r["construct_id"]] for r in matched.values())),
            "structure_constructs": dict(
                Counter(sources[c] for c in sorted({r["construct_id"] for r in matched.values()}))
            ),
            "fallback_rows": len(labels) - len(matched),
        },
        "full": _summary(full, labels),
        "matched": _summary(subset, matched),
        "full_on_matched": _slice_summary(full, matched),
        "missing": _slice_summary(full, missing) if missing else None,
        "fallback": _summary(fallback, labels),
        "scope": "Retrospective interval MAE in percentage points. ESM includes conditions. "
        "Quality adds coverage and source, geometry also adds structural descriptors. "
        "Matched runs restrict both training and test to structure coverage. "
        "Full_on_matched and missing slice the original full predictions by test coverage. "
        "The slices may share groups and studies. Fallback uses full-cohort ESM outside "
        "matched rows, so its differences include training coverage changes.",
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--outputs", type=Path, default=Path("outputs"))
    print(json.dumps(run_audit(parser.parse_args().outputs), indent=2, allow_nan=False))
