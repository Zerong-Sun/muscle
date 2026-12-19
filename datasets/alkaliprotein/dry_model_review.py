"""Recount archived enzyme and pH optimum tests without executing any model."""

import argparse
import json
import math
import re
import sqlite3
from collections import Counter
from contextlib import closing
from pathlib import Path
from statistics import fmean

import audit_matched_modalities as base
from audit_frozen_performance import _verify_files

CLAIMS = {"ProteinMPNN": "negative_log_probability", "MaskRGNN": "exp_mean_position_entropy"}
OFFICIAL = base.FEATURES | {
    "M0": "constant",
    "M3_35M": "esm35m",
    "M3": "esm150m",
    "M4": "esm1v",
    "M5": "esm1v_phopt",
    "M6": "rlattr",
}
TRANSFER = {
    "constant": "constant",
    "conditions": "conditions",
    "physchem": "conditions_sequence",
    "esm35": "esm35m",
    "esm150": "esm150m",
} | {
    k: k
    for k in (
        "conditions_phopt",
        "conditions_phopt_shrunk",
        "conditions_phopt_phenv",
        "physchem_phopt_phenv",
        "esm35_phopt_phenv",
    )
}
PH_MODELS = ("composition_ridge", "round_one_selected", "round_two_selected")


def _verify(path, expected):
    if base._hash(path) != expected:
        raise ValueError(f"Checksum mismatch for {path.name}")


def _provenance(root, meta, checks):
    ephod = root / "ephod"
    capture = ephod / "official-capture/capture.json"
    info = json.loads(capture.read_text())
    _verify(ephod / "eligible_enzyme_chains.fasta", info["fasta_sha256"])
    for output in ("esm1v_means.csv", "embeddings.csv", "phopt_predictions.csv"):
        _verify(capture.parent / output, info["outputs_sha256"][output])
    for model, names in {
        "M3": ("esm2_150m",),
        "M3_35M": ("esm2_35m",),
        "M4": ("esm1v",),
        "M5": ("esm1v", "phopt"),
        "M6": ("rlattr",),
    }.items():
        for name, block in zip(names, meta["model_cache_provenance"][model], strict=True):
            cache = block["cache"]
            directory = root / "embeddings" if name.startswith("esm2") else ephod / "cache"
            path = directory / f"{name}.npz"
            _verify(path, cache["npz_sha256"])
            if Path(block["file"]).name != path.name:
                raise ValueError("Wrong cache for archived representation")
            if name.startswith("esm2"):
                if cache["model"] != name.split("_")[1]:
                    raise ValueError("Wrong ESM size")
            elif cache["capture_sha256"] != base._hash(capture) or any(
                cache[k] != v for k, v in info.items()
            ):
                raise ValueError("Mismatch with official EpHod capture")
    aux = root / "ephod-training/transfer-features"
    manifest = json.loads((aux / "feature_manifest.json").read_text())
    if (
        manifest["fit_uses_assay_outcomes"] is not False
        or manifest["views_manifest_sha256"] != checks["views_manifest_sha256"]
    ):
        raise ValueError("Invalid auxiliary endpoint linkage")
    _verify(aux / "ephod_transfer_features.csv", manifest["table_sha256"])
    _verify(ephod / "auxiliary-data/phopt_manifest.json", manifest["phopt_manifest_sha256"])
    _verify(ephod / "pretraining-data/phenv_manifest.json", manifest["phenv_manifest_sha256"])


def _folds(records, labels, cohort):
    folds = base._unique(
        (
            r
            for r in records
            if r["protocol"] == base.STRICT
            and r["task_id"] == base.ENZYME
            and r.get("cohort", "matched") == cohort
        ),
        "fold_id",
    )
    counts = Counter(v["fold_id"] for v in labels.values())
    if folds.keys() != counts.keys():
        raise ValueError("Different held-out folds")
    for key, n in counts.items():
        f = folds[key]
        if (
            f["held_rows"] != n
            or f.get("train_rows", f.get("training_rows")) != len(labels) - n
            or f["status"] != "scored"
        ):
            raise ValueError("Inconsistent training or test coverage")


def _collect(rows, labels, cohort, aliases, predictions):
    found = {name: {} for name in aliases.values()}
    for r in rows:
        if (
            r["protocol"] != base.STRICT
            or r["task_id"] != base.ENZYME
            or r["cohort"] != cohort
            or r["model"] not in aliases
        ):
            continue
        k, model = r["observation_id"], aliases[r["model"]]
        if k in found[model] or k not in labels or r["fold_id"] != labels[k]["fold_id"]:
            raise ValueError("Duplicate or mismatched held-out prediction")
        found[model][k] = base._distance({"domain": "enzyme"} | r, labels[k])
        p = float(r["prediction"])
        if not math.isclose(predictions.setdefault((model, k), p), p, rel_tol=0, abs_tol=1e-10):
            raise ValueError("Unmatched controls across archives")
    if any(v.keys() != labels.keys() for v in found.values()):
        raise ValueError("Incomplete model comparison")
    return found


def _contact(root, labels, views_hash):
    directory = root / "ephod"
    audit = json.loads((directory / "joint_contact_summary.json").read_text())
    if audit["frozen_views_manifest_sha256"] != views_hash:
        raise ValueError("Different training-contact views")
    rows = base._rows(
        directory / "eligible_observations.csv", audit["eligible_observations_csv_sha256"]
    )
    query = base._unique((r for r in rows if r["task_id"] == base.ENZYME), "observation_id")
    if query.keys() != labels.keys() or any(
        labels[k]["construct_id"] != v["construct_id"] for k, v in query.items()
    ):
        raise ValueError("Training-contact observations disagree")
    ids = {r["sequence_sha256"] for r in query.values()}
    result = {"chains": len(ids)}
    for name, filename, suffix in (
        ("phopt", "phopt_contact_by_chain.csv", "train"),
        ("phenv", "phenv-audit/phenv_contact_by_chain.csv", "training"),
    ):
        contacts = base._unique(
            base._rows(directory / filename, audit["sources"][name]["contact_csv_sha256"]),
            "sequence_sha256",
        )
        result[name] = {
            "exact": sum(contacts[k]["exact_" + suffix].lower() in ("1", "true") for k in ids),
            "identity_ge_30pct": sum(
                float(contacts[k]["max_identity_" + suffix] or 0) >= 0.3 for k in ids
            ),
        }
    return result


def _enzyme(root):
    study = root / "ephod-training"
    checks = _verify_files(study)
    views = root / "views/views_manifest.json"
    labels = base._labels(views.parent, json.loads(views.read_text()))
    baseline = root / "ephod/matched-baselines"
    meta = json.loads((baseline / "development_metrics.json").read_text())
    if (
        meta["views_manifest_sha256"] != checks["views_manifest_sha256"]
        or meta["identity_threshold_pct"] != 40
    ):
        raise ValueError("Different frozen endpoint or homology threshold")
    _provenance(root, meta, checks)
    checks["ephod_predictions_sha256"] = meta["prediction_table_sha256"]
    _verify(study / "plan-baseline/development_predictions.csv", meta["prediction_table_sha256"])
    predictions = {}
    _folds(meta["folds"], labels, "matched_ephod")
    errors = _collect(
        base._rows(baseline / "development_predictions.csv", meta["prediction_table_sha256"]),
        labels,
        "matched_ephod",
        OFFICIAL,
        predictions,
    )
    transfer = study / "endpoint-round-2"
    _folds(json.loads((transfer / "metrics.json").read_text())["folds"], labels, "matched")
    local = _collect(
        base._rows(transfer / "heldout_predictions.csv"), labels, "matched", TRANSFER, predictions
    )
    errors = local | errors
    groups = {k: base._group_means(v, labels, "group_id") for k, v in errors.items()}
    studies = {k: base._group_means(v, labels, "study_id") for k, v in errors.items()}
    pairs = {m: (m, "conditions") for m in errors if m != "conditions"}
    pairs.update(
        {
            "esm1v_phopt": ("esm1v_phopt", "esm1v"),
            "rlattr": ("rlattr", "esm1v"),
            "physchem_phopt_phenv": ("physchem_phopt_phenv", "conditions_sequence"),
            "esm35_phopt_phenv": ("esm35_phopt_phenv", "esm35m"),
            **{f"rlattr_vs_{r}": ("rlattr", r) for r in ("conditions", "esm35m", "esm150m")},
        }
    )
    paired = {}
    for name, (model, ref) in pairs.items():
        delta = [v - groups[ref][g] for g, v in groups[model].items()]
        loo = (
            [fmean(delta[:i] + delta[i + 1 :]) for i in range(len(delta))] if len(delta) > 1 else []
        )
        paired[name] = {
            "reference": ref,
            "group_delta_pp": fmean(delta),
            "groups_improved": sum(d < 0 for d in delta),
            "groups": len(delta),
            "omit_one_group_delta_range_pp": [min(loo), max(loo)] if loo else None,
        }
    return {
        "endpoint": base.ENZYME,
        "protocol": base.STRICT,
        "coverage": {
            "rows": len(labels),
            **{
                k: len({v[k] for v in labels.values()})
                for k in ("study_id", "group_id", "construct_id")
            },
        },
        "study_macro_mae_pp": {m: fmean(v.values()) for m, v in studies.items()},
        "group_macro_mae_pp": {m: fmean(v.values()) for m, v in groups.items()},
        "paired": paired,
        "auxiliary_training_contact": _contact(root, labels, checks["views_manifest_sha256"]),
    }, checks


def _metrics(values):
    errors, weights = zip(*values, strict=True)
    return {
        "rows": len(values),
        "mae_ph": fmean(map(abs, errors)),
        "weighted_mae_ph": fmean(map(abs, errors), weights=weights),
        "rmse_ph": math.sqrt(fmean(e * e for e in errors)),
        "mean_error_ph": fmean(errors),
    }


def _phopt(root):
    directory = root / "ephod-training/phopt"
    meta = json.loads((directory / "training_report.json").read_text())
    source = root / "ephod/auxiliary-data"
    _verify(source / "phopt_manifest.json", meta["data_manifest_sha256"])
    manifest = json.loads((source / "phopt_manifest.json").read_text())
    _verify(directory / "model.joblib", meta["artifacts"]["model.joblib"])
    splits = Counter()
    seen = set()
    test = {}
    for row in base._rows(source / "phopt.csv", meta["data_table_sha256"]):
        split = row["fit_split"]
        splits[split] += 1
        if split in ("training", "validation"):
            seen.add(row["sequence_sha256"])
        elif split == "testing":
            if row["source_row"] in test:
                raise ValueError("Duplicate pH test row")
            test[row["source_row"]] = row
    hashes = {r["sequence_sha256"] for r in test.values()}
    rows = base._unique(
        base._rows(directory / "test_predictions.csv", meta["artifacts"]["test_predictions.csv"]),
        "source_row",
    )
    if (
        rows.keys() != test.keys()
        or hashes & seen
        or splits != manifest["fit_split_rows"]
        or manifest["table"]["sha256"] != meta["data_table_sha256"]
        or any(splits[k] != v for k, v in meta["rows"].items())
    ):
        raise ValueError("Inconsistent pH test partition")
    buckets = {m: {} for m in PH_MODELS}
    for key, row in rows.items():
        original = test[key]
        y, weight, identity = (
            float(row["phopt"]),
            float(original["sample_weight"]),
            float(row["max_detected_train_identity"]),
        )
        if (
            row["sequence_sha256"] != original["sequence_sha256"]
            or y != float(original["phopt"])
            or not 0 <= identity <= 1
            or not weight > 0
        ):
            raise ValueError("Inconsistent pH test label")
        slices = {
            "all": True,
            "ph_at_least_9": y >= 9,
            "ph_at_least_10": y >= 10,
            "source_flagged_lt20_identity": original["official_test_lt20_to_train"].lower()
            == "true",
            "no_detected_full_coverage_hit_ge30_identity": identity < 0.3,
            "has_detected_full_coverage_hit_ge30_identity": identity >= 0.3,
        }
        for model in PH_MODELS:
            for name, take in slices.items():
                if take:
                    buckets[model].setdefault(name, []).append((float(row[model]) - y, weight))
    test_metrics = {m: {k: _metrics(v) for k, v in data.items()} for m, data in buckets.items()}
    for model, results in test_metrics.items():
        expected = meta["test"][model]
        if results.keys() != expected.keys() or any(
            not math.isclose(v, expected[key][field], rel_tol=1e-10, abs_tol=1e-10)
            for key, item in results.items()
            for field, v in item.items()
        ):
            raise ValueError("Archived pH test metrics disagree")
    return {
        "fit_split_rows": dict(splits),
        "distinct_test_sequences": len(hashes),
        "test": test_metrics,
        "test_sha256": meta["artifacts"]["test_predictions.csv"],
    }


def _local_search(path):
    # Search for explicit model attributions in the local assay and construct metadata.
    result = {}
    with closing(sqlite3.connect(path.resolve().as_uri() + "?mode=ro&immutable=1", uri=True)) as db:
        for table in ("evidence_views", "constructs", "supplemental_reference_evidence"):
            columns = [r[1].replace('"', '""') for r in db.execute(f'PRAGMA table_info("{table}")')]
            terms = " || ' ' || ".join(f"coalesce(\"{c}\",'')" for c in columns)
            n, hits = db.execute(f"""
                SELECT count(*),sum(instr(txt,'proteinmpnn')>0 OR instr(txt,'maskrgnn')>0)
                FROM (SELECT replace(replace(replace(lower({terms}),' ',''),'-',''),'_','')
                    AS txt FROM "{table}")
            """).fetchone()
            result[table] = {"rows": n, "explicit_model_mentions": hits or 0}
    return result


def _model_outputs(directory):
    sums = {}
    for line in (directory / "SHA256SUMS.txt").read_text().splitlines():
        digest, name = line.split(maxsplit=1)
        if name in sums:
            raise ValueError("Repeated checksum entry")
        sums[name] = digest
    result = {}
    for model, metric in CLAIMS.items():
        path = directory / f"{model}.json"
        _verify(path, sums[path.name])
        record = json.loads(path.read_text())
        if (
            record["schema"] != "alkaliprotein.model_output_audit.v1"
            or record["model"] != model
            or record["metric"] != metric
            or record["status"] != "format_checked_only"
            or record["alkali_retention"] is not None
            or sum(record["roles"].values()) != record["records"]
            or sum(record["chain_count_histogram"].values()) != record["records"]
            or not 0 < record["distinct_sequence_strings"] <= record["records"]
            or not all(
                re.fullmatch("[0-9a-f]{64}", record[k])
                for k in ("fasta_sha256", "reference_source_sha256")
            )
        ):
            raise ValueError("Model summary requires reassessment")
        result[model] = {
            k: record[k]
            for k in (
                "records",
                "roles",
                "chain_count_histogram",
                "distinct_sequence_strings",
                "metric",
                "status",
                "alkali_retention",
            )
        }
        result[model].update(json_sha256=sums[path.name], eligible_for_paired_test=False)
    return result


def run_audit(outputs: Path) -> dict:
    root = outputs / "alkali-mac-training"
    enzyme, checks = _enzyme(root)
    records = _model_outputs(outputs / "alkaliprotein/review-2026-12-13")
    records["local_search"] = _local_search(root / "ephod-training/data/training.sqlite")
    return {
        "enzyme": enzyme,
        "phopt": _phopt(root),
        "model_outputs": records,
        "checks": checks,
        "scope": "Enzyme interval errors are percentage points, with matched strict folds. "
        "ESM-1v plus official EpHod scalar and RLATtr are distinct from local pH transfer. "
        "The separate pH optimum test is in pH units. JSON digests check archived "
        "summaries only. Local text searches cannot exclude unlabeled external data.",
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--outputs", type=Path, default=Path("outputs"))
    print(json.dumps(run_audit(parser.parse_args().outputs), indent=2, allow_nan=False))
