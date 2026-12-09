"""Fit independent assay endpoints with frozen group evaluation and nested selection."""

import argparse
import csv
import json
from collections import Counter, defaultdict
from pathlib import Path
from typing import NamedTuple

import numpy as np
from build_dataset import digest
from mac_training_baselines import (
    apply_linear_parameters,
    by_group,
    conditions,
    fit_linear_parameters,
    fit_transform_state,
    group_weights,
    label_interval,
    load_embeddings,
    pool,
    read_table,
    sequence_features,
    summarize,
    transform,
)
from verify_dataset import require, verify


class Model(NamedTuple):
    name: str
    blocks: tuple[str, ...]
    auxiliary_weight: float = 1.0


BASELINES = (
    Model("constant", ()),
    Model("conditions", ("condition",)),
    Model("physchem", ("condition", "physchem")),
    Model("esm35", ("condition", "esm35")),
    Model("esm150", ("condition", "esm150")),
)
PHOPT = Model("conditions_phopt", ("condition", "phopt"))
JOINT = (
    Model("conditions_phopt_shrunk", ("condition", "phopt"), 0.35),
    Model("conditions_phopt_phenv", ("condition", "auxiliary"), 0.35),
    Model("physchem_phopt_phenv", ("condition", "physchem", "auxiliary"), 0.35),
    Model("esm35_phopt_phenv", ("condition", "esm35", "auxiliary"), 0.35),
)
TASK_FIELDS = ("task_id", "domain", "unit")
PROTOCOLS = {"leave_study_out", "leave_family_out", "joint_strict", "same_family_new_variant"}
THRESHOLD = "40"
EXPOSURE_SUPPORT = (
    "exposure_ph",
    "exposure_temperature_c",
    "exposure_duration_h",
    "exposure_alkali_molar",
    "exposure_cycles",
)


def endpoint(row):
    return tuple(row[name] for name in TASK_FIELDS)


def read_auxiliary(path, views_manifest):
    manifest = json.loads((path / "feature_manifest.json").read_text(encoding="utf-8"))
    table = path / "ephod_transfer_features.csv"
    require(manifest["views_manifest_sha256"] == digest(views_manifest), "Auxiliary view changed")
    require(manifest["table_sha256"] == digest(table), "Auxiliary feature file changed")
    require(manifest["fit_uses_assay_outcomes"] is False, "Auxiliary labels must be independent")
    with table.open(encoding="utf-8", newline="") as handle:
        return {
            row["sequence_sha256"]: np.array(
                [float(row[k]) for k in ("phopt", "phenv", "phopt_with_phenv")]
            )
            for row in csv.DictReader(handle)
        }


def load_data(views, embeddings, auxiliary):
    manifest_path = views / "views_manifest.json"
    provenance = json.loads(manifest_path.read_text(encoding="utf-8"))
    observations = {
        row["observation_id"]: row
        for row in read_table(views, "observations.csv", provenance)
        if row["model_eligible"] == "true"
    }
    keys = {row["construct_id"] for row in observations.values()}
    chains = {
        row["construct_id"]: json.loads(row["chains_json"])
        for row in read_table(views, "constructs.csv", provenance)
        if row["construct_id"] in keys
    }
    require(chains.keys() == keys and all(chains.values()), "Missing chains for eligible assays")
    embeddings, _ = load_embeddings(embeddings)
    auxiliary_vectors = read_auxiliary(auxiliary, manifest_path)
    feature_blocks = defaultdict(dict)
    for cid, parts in chains.items():
        feature_blocks["physchem"][cid] = np.array(sequence_features(parts))
        for cache, block in (("M3_35M", "esm35"), ("M3", "esm150")):
            vectors = pool(cid, parts, embeddings, cache)
            require(vectors is not None, f"{cid} lacks {block} on the comparison cohort")
            feature_blocks[block][cid] = np.concatenate(vectors)
        if len(parts) == 1:
            vector = auxiliary_vectors[parts[0]["sequence_sha256"]]
            feature_blocks["phopt"][cid] = vector[:1]
            feature_blocks["auxiliary"][cid] = vector
    folds = defaultdict(list)
    for row in read_table(views, "split_manifest.csv", provenance):
        protocol = row["protocol"]
        if protocol not in PROTOCOLS or row["assignment"] not in {"train", "test"}:
            continue
        if protocol != "same_family_new_variant" and row["identity_threshold_pct"] != THRESHOLD:
            continue
        require(row["partition"] == "development", "A held-out partition entered model selection")
        if row["observation_id"] in observations:
            folds[protocol, row["fold_id"]].append(row)
    return observations, feature_blocks, folds, chains


def get_block(rows, name, blocks):
    if name == "condition":
        values, categories = zip(*(conditions(row) for row in rows), strict=True)
        return np.array(values), categories
    return np.array([blocks[name][row["construct_id"]] for row in rows]), None


def design(rows, recipe, blocks, states=None):
    fitted, matrix = {}, [np.empty((len(rows), 0))]
    for name in recipe.blocks:
        x, categories = get_block(rows, name, blocks)
        state = fit_transform_state(x, categories) if states is None else states[name]
        fitted[name] = state
        scale = recipe.auxiliary_weight if name in {"auxiliary", "phopt"} else 1.0
        matrix.append(transform(x, categories, state) * scale)
    return np.column_stack(matrix), fitted


def fit_model(train, recipe, blocks):
    matrix, state = design(train, recipe, blocks)
    bounds = np.array([label_interval(row) for row in train])
    coef, center, scale = fit_linear_parameters(
        matrix, bounds, group_weights(train), train[0]["unit"]
    )
    return {
        "recipe": recipe._asdict(),
        "transform": state,
        "coefficients": coef.tolist(),
        "center": center,
        "scale": scale,
    }


def predict_model(held, fitted, blocks):
    recipe = Model(**fitted["recipe"])
    matrix, _ = design(held, recipe, blocks, fitted["transform"])
    return apply_linear_parameters(
        matrix, np.array(fitted["coefficients"]), fitted["center"], fitted["scale"]
    )


def group_split(rows, ids):
    groups = defaultdict(list)
    for row in rows:
        groups[ids[row["observation_id"]]].append(row)
    return groups


def inner_select(train, ids, recipes, blocks):
    groups = group_split(train, ids)
    # One group for evaluation and at least two on the fit side of an inner fold.
    if len(groups) < 3:
        return BASELINES[1], {}, "insufficient_independent_inner_groups"
    losses = defaultdict(list)
    for key, held in sorted(groups.items()):
        inner_train = [row for group, members in groups.items() if group != key for row in members]
        bounds = np.array([label_interval(row) for row in held])
        for recipe in recipes:
            prediction = predict_model(held, fit_model(inner_train, recipe, blocks), blocks)
            error = np.abs(prediction - np.clip(prediction, bounds[:, 0], bounds[:, 1]))
            losses[recipe.name].append(float(error.mean()))
    scores = {name: float(np.mean(values)) for name, values in losses.items()}
    chosen = min(recipes, key=lambda recipe: scores[recipe.name])
    return chosen, scores, "inner_group_macro_interval_mae"


def allowed_recipes(rows, blocks):
    use_auxiliary = rows[0]["domain"] == "enzyme" and all(
        row["construct_id"] in blocks["auxiliary"] for row in rows
    )
    return (PHOPT, *JOINT) if use_auxiliary else ()


def prediction_row(row, value, model, protocol, fold, group):
    lo, hi = label_interval(row)
    return {
        **{
            k: row[k]
            for k in (
                *TASK_FIELDS,
                "observation_id",
                "study_id",
                "family_id",
                "construct_id",
                "label_kind",
            )
        },
        "protocol": protocol,
        "fold_id": fold,
        "group_id": group,
        "cohort": "matched",
        "model": model,
        "lower": lo if np.isfinite(lo) else None,
        "upper": hi if np.isfinite(hi) else None,
        "prediction": float(value),
    }


def evaluate(observations, blocks, folds, round_number):
    results, dispositions, selections = [], [], []
    for (protocol, fold), split in sorted(folds.items()):
        tasks = defaultdict(lambda: {"train": [], "test": []})
        ids = {}
        for entry in split:
            oid = entry["observation_id"]
            row = observations[oid]
            tasks[endpoint(row)][entry["assignment"]].append(row)
            ids[oid] = entry["group_id"]
        for task, parts in sorted(tasks.items()):
            train, held = parts["train"], parts["test"]
            if not held:
                continue
            train_groups, held_groups = group_split(train, ids), group_split(held, ids)
            require(
                not train_groups.keys() & held_groups.keys(), f"Split group crossover in {fold}"
            )
            require(
                not {r["construct_id"] for r in train} & {r["construct_id"] for r in held},
                f"Construct crossover in {fold}",
            )
            info = dict(
                zip(TASK_FIELDS, task, strict=True),
                protocol=protocol,
                fold_id=fold,
                training_rows=len(train),
                held_rows=len(held),
                status="scored",
            )
            dispositions.append(info)
            if len(train_groups) < 2 or (
                protocol != "same_family_new_variant" and len({r["study_id"] for r in train}) < 2
            ):
                info["status"] = "insufficient_independent_training_support"
                continue
            auxiliary = allowed_recipes(train + held, blocks)
            recipes = [(recipe.name, recipe) for recipe in BASELINES]
            if auxiliary:
                recipes.append((PHOPT.name, PHOPT))
            if round_number == 2:
                recipes.extend((recipe.name, recipe) for recipe in auxiliary[1:])
                chosen, scores, reason = inner_select(
                    train, ids, (*BASELINES[1:], *auxiliary[1:]), blocks
                )
                selections.append(
                    {**info, "chosen": chosen.name, "inner_scores": scores, "reason": reason}
                )
                recipes.append(("nested_selection", chosen))
            for name, recipe in recipes:
                prediction = predict_model(held, fit_model(train, recipe, blocks), blocks)
                for row, value in zip(held, prediction, strict=True):
                    results.append(
                        prediction_row(row, value, name, protocol, fold, ids[row["observation_id"]])
                    )
    return results, dispositions, selections


def chain_signature(chains):
    return sorted(
        (chain["sequence_sha256"], chain["chain_role"], str(chain.get("copy_number") or ""))
        for chain in chains
    )


def exposure_support(rows):
    support = {}
    for field in EXPOSURE_SUPPORT:
        values = [float(row[field]) for row in rows if row.get(field) not in (None, "")]
        support[field] = [min(values), max(values)] if values else None
    return support


def freeze(observations, blocks, folds, chains, output, dispositions, provenance):
    rows_by_task = defaultdict(list)
    for row in observations.values():
        rows_by_task[endpoint(row)].append(row)
    groups = defaultdict(dict)
    for (protocol, _), entries in folds.items():
        for entry in entries:
            groups[protocol][entry["observation_id"]] = entry["group_id"]
    scored = defaultdict(set)
    for disposition in dispositions:
        if disposition["status"] == "scored":
            scored[endpoint(disposition)].add(disposition["protocol"])
    models = []
    for task, rows in sorted(rows_by_task.items()):
        available = scored[task]
        mode = "joint_strict" if "joint_strict" in available else "same_family_new_variant"
        ids = {
            row["observation_id"]: groups[mode].get(row["observation_id"], row["study_id"])
            for row in rows
        }
        if mode in available:
            aux = allowed_recipes(rows, blocks)
            chosen, scores, _ = inner_select(rows, ids, (*BASELINES[1:], *aux[1:]), blocks)
            status = (
                "retrospective_development_candidate"
                if mode == "joint_strict"
                else "within_family_development_candidate"
            )
        else:
            chosen, scores, status = BASELINES[0], {}, "exploratory_observed_construct_prior"
        fitted = fit_model(rows, chosen, blocks)
        before = predict_model(rows, fitted, blocks)
        after = predict_model(rows, json.loads(json.dumps(fitted)), blocks)
        require(np.array_equal(before, after), f"Frozen model {task} failed reloading")
        models.append(
            {
                **dict(zip(TASK_FIELDS, task, strict=True)),
                "status": status,
                "training_rows": len(rows),
                "training_observation_ids": sorted(row["observation_id"] for row in rows),
                "studies": sorted({r["study_id"] for r in rows}),
                "selection_groups": len(set(ids.values())),
                "scored_protocols": sorted(available),
                "inner_scores": scores,
                "construct_ids": sorted({row["construct_id"] for row in rows}),
                "known_constructs": {
                    cid: chain_signature(chains[cid])
                    for cid in sorted({r["construct_id"] for r in rows})
                },
                "family_ids": sorted({row["family_id"] for row in rows}),
                "protocol_ids": sorted({row["readout_id"] for row in rows}),
                "exposure_ids": sorted({row["exposure_id"] for row in rows}),
                "denominators": sorted({row["denominator"] for row in rows}),
                "exposure_support": exposure_support(rows),
                "model": fitted,
                "conditions_fallback": fit_model(rows, BASELINES[1], blocks) if available else None,
                "calibration": "not_calibrated_for_external_use",
                "roundtrip_max_difference": float(np.max(np.abs(before - after))),
            }
        )
    root = {"scope": "independent endpoints; retrospective only", **provenance, "models": models}
    (output / "frozen_endpoint_models.json").write_text(
        json.dumps(root, indent=2) + "\n", encoding="utf-8"
    )


def detailed_metrics(predictions, observations):
    comparisons = dict.fromkeys({row["model"] for row in predictions}, "conditions")
    results = summarize(predictions, comparisons, observations)
    groups = defaultdict(list)
    fields = ("protocol", "task_id", "unit", "model")
    for row in predictions:
        groups[tuple(row[key] for key in fields)].append(row)
    for result in results:
        rows = groups[tuple(result[key] for key in fields)]
        result["construct"] = by_group(rows, "construct_id")
        result["held_label_counts"] = dict(Counter(row["label_kind"] for row in rows))
        widths = [row["upper"] - row["lower"] for row in rows if row["label_kind"] == "interval"]
        result["interval_width_median"] = float(np.median(widths)) if widths else None
        strata = defaultdict(list)
        for row in rows:
            if row["label_kind"] == "interval":
                width = row["upper"] - row["lower"]
                key = (
                    "narrow_interval"
                    if width <= result["interval_width_median"]
                    else "wide_interval"
                )
            else:
                key = row["label_kind"]
            lower = row["lower"] if row["lower"] is not None else -np.inf
            upper = row["upper"] if row["upper"] is not None else np.inf
            value = row["prediction"]
            strata[key].append(abs(value - min(max(value, lower), upper)))
        result["held_error_by_label"] = {
            key: {"rows": len(values), "interval_mae": float(np.mean(values))}
            for key, values in strata.items()
        }
    return results


def registry_check(directory, views_manifest, observations):
    path = directory / "manifest.json"
    manifest = json.loads(path.read_text(encoding="utf-8"))
    require(
        manifest["frozen_views_manifest_sha256"] == digest(views_manifest), "Registry view differs"
    )
    table = directory / "evidence_views.csv"
    entry = manifest["tables"].get(table.name) or manifest["tables"][table.stem]
    require(entry["sha256"] == digest(table), "Registry evidence table differs")
    with table.open(encoding="utf-8", newline="") as handle:
        rows = {
            row["observation_id"]: row
            for row in csv.DictReader(handle)
            if row["evidence_layer"] == "A"
        }
    require(
        rows.keys() == observations.keys(), "Registry A population differs from frozen assay inputs"
    )
    for oid, row in rows.items():
        require(
            endpoint(row) == endpoint(observations[oid]), f"Registry endpoint differs for {oid}"
        )
    return digest(path)


def public_population(snapshot, observations):
    manifest_path = snapshot / "manifest.json"
    manifest_sha = digest(manifest_path)
    require(
        json.loads(manifest_path.read_text(encoding="utf-8"))["scope"] == "redistribution_reviewed",
        "The public snapshot must have redistribution-reviewed scope",
    )
    tables = verify(snapshot)
    require(digest(manifest_path) == manifest_sha, "The public snapshot manifest changed")
    reviewed = {
        row["observation_id"]: row
        for row in tables["observations"]
        if row["candidate_status"] == "direct_full_sequence_candidate"
    }
    overlap = reviewed.keys() & observations.keys()
    for oid in overlap:
        fields = (*TASK_FIELDS, "label_kind", "value", "lower", "upper", "denominator")
        require(
            observations[oid]["redistribution"] == "reviewed"
            and all(reviewed[oid][key] == observations[oid][key] for key in fields),
            f"Published measurement changed in local cohort: {oid}",
        )
    return overlap, {
        "snapshot_manifest_sha256": manifest_sha,
        "published_direct_candidate_rows": len(reviewed),
        "published_candidates_already_in_development": len(overlap),
        "remaining_published_candidates": len(reviewed) - len(overlap),
        "evaluation": "nested historical group validation; public overlap is not a new test",
    }


def run(args):
    observations, blocks, folds, chains = load_data(args.views, args.embedding, args.auxiliary)
    provenance = {
        "views_manifest_sha256": digest(args.views / "views_manifest.json"),
        "auxiliary_manifest_sha256": digest(args.auxiliary / "feature_manifest.json"),
        "training_code_sha256": digest(Path(__file__)),
        "training_population": "redistribution_reviewed_public"
        if args.public_only
        else "local_reviewed",
    }
    if args.registry:
        provenance["registry_manifest_sha256"] = registry_check(
            args.registry, args.views / "views_manifest.json", observations
        )
    if args.public_snapshot:
        overlap, boundary = public_population(args.public_snapshot, observations)
        provenance["public_evaluation_boundary"] = boundary
        if args.public_only:
            observations = {oid: row for oid, row in observations.items() if oid in overlap}
            folds = {
                key: [row for row in split if row["observation_id"] in overlap]
                for key, split in folds.items()
            }
    predictions, dispositions, selections = evaluate(observations, blocks, folds, args.round)
    require(predictions, "No developmental predictions produced")
    args.output.mkdir(parents=True, exist_ok=True)
    table = args.output / "heldout_predictions.csv"
    with table.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=predictions[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(predictions)
    report = {
        "round": args.round,
        "scope": "existing-data nested group evaluation; no untouched public test asserted",
        **provenance,
        "heldout_predictions_sha256": digest(table),
        "candidate_selection": selections,
        "folds": dispositions,
        "training_redistribution_status": dict(
            Counter(row["redistribution"] for row in observations.values())
        ),
        "metrics": detailed_metrics(predictions, observations),
    }
    if args.round == 2:
        previous = json.loads(args.previous_report.read_text(encoding="utf-8"))
        require(previous["round"] == 1, "Previous report has to be from round one")
        for name in ("views_manifest_sha256", "auxiliary_manifest_sha256", "training_population"):
            require(previous[name] == provenance[name], "Optimization rounds used different data")
        report["previous_report_sha256"] = digest(args.previous_report)
        embedding_checkpoints = {}
        for item in args.embedding:
            name, path = item.split("=", 1)
            cache_manifest = json.loads(Path(f"{path}.json").read_text(encoding="utf-8"))
            embedding_checkpoints[name] = {
                field: cache_manifest[field] for field in ("revision", "pooling", "model")
            }
        freeze(
            observations,
            blocks,
            folds,
            chains,
            args.output,
            dispositions,
            {**provenance, "embedding_checkpoints": embedding_checkpoints},
        )
        report["frozen_models_sha256"] = digest(args.output / "frozen_endpoint_models.json")
    (args.output / "metrics.json").write_text(
        json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8"
    )
    print(
        f"Round {args.round}: {len(predictions):,} held-out predictions, "
        f"{len(observations)} eligible rows"
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--views", type=Path, required=True)
    parser.add_argument("--auxiliary", type=Path, required=True)
    parser.add_argument("--embedding", action="append", required=True)
    parser.add_argument("--registry", type=Path)
    parser.add_argument("--previous-report", type=Path)
    parser.add_argument("--public-snapshot", type=Path)
    parser.add_argument("--public-only", action="store_true")
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--round", type=int, choices=(1, 2), required=True)
    options = parser.parse_args()
    if options.round == 2 and not options.previous_report:
        parser.error("--previous-report is required for round two")
    if options.public_only and not options.public_snapshot:
        parser.error("--public-snapshot is required with --public-only")
    run(options)
