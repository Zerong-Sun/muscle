"""Fit independent alkali endpoint heads using nested development-only validation."""

import argparse
import csv
import json
from collections import Counter, defaultdict
from hashlib import sha256
from pathlib import Path
from time import perf_counter

import numpy as np
import torch
from build_report_views import digest
from mac_training_baselines import (
    EXPOSURE_COLUMNS,
    EXPOSURE_DETAILS,
    READOUT_ALIASES,
    by_group,
    conditions,
    fold_transform,
    group_weights,
    label_interval,
    load_embeddings,
    metrics,
    pool,
    read_table,
    sequence_features,
)
from torch import nn
from verify_dataset import require

SEEDS = (13, 17, 23, 31, 43)
LEARNING_RATES = (0.001, 0.0003)
PATIENCE = 20
MAX_EPOCHS = 80
CONTROL_MODELS = ("M0", "M1", "M1_rbf", "M2", "M3", "M3_rbf", "M3_35M")
PRIMARY_TASK = "enzyme_residual_activity_after_alkali"
AUGMENTATION_ARMS = {
    "no_augmentation": (0.0, 0.0),
    "dropout_0p10": (0.10, 0.0),
    "dropout_0p10_plus_embedding_mask_0p10": (0.10, 0.10),
}


class IndependentHead(nn.Module):
    def __init__(self, widths, dropout=0.1):
        super().__init__()
        embedding, sequence, exposure, readout = widths
        self.exposure = nn.Sequential(nn.Linear(exposure, 32), nn.ReLU())
        self.readout = nn.Sequential(nn.Linear(readout, 16), nn.ReLU())
        self.head = nn.Sequential(
            nn.Linear(embedding + sequence + 32 + 16, 32),
            nn.ReLU(),
            nn.Dropout(dropout),
            nn.Linear(32, 1),
        )

    def forward(self, embedding, sequence, exposure, readout):
        inputs = torch.cat((embedding, sequence, self.exposure(exposure), self.readout(readout)), 1)
        return self.head(inputs).squeeze(-1)


def condition_branches(row):
    values, categories = conditions(row)
    split = len(EXPOSURE_COLUMNS) + len(EXPOSURE_DETAILS)
    until = split + len(READOUT_ALIASES)
    reference, alkali, challenge, mode, assay = categories
    return (
        (values[:split] + values[until:], (alkali, challenge, mode)),
        (values[split:until], (reference, assay)),
    )


def normalized_branches(train_rows, held_rows, branch):
    train_values, train_categories = zip(
        *(branch[row["observation_id"]] for row in train_rows), strict=True
    )
    held_values, held_categories = zip(
        *(branch[row["observation_id"]] for row in held_rows), strict=True
    )
    return fold_transform(
        np.array(train_values),
        np.array(held_values),
        train_categories,
        held_categories,
    )


def pca_blocks(train_keys, held_keys, embeddings):
    unique = np.array([embeddings[key] for key in sorted(set(train_keys))])
    center = unique.mean(axis=0)
    _, singular_values, directions = np.linalg.svd(unique - center, full_matrices=False)
    rank = int((singular_values > 1e-8).sum())
    dimensions = min(16, len(unique) - 1, rank)
    basis = directions[:dimensions].T
    projected = (np.array([embeddings[k] for k in train_keys + held_keys]) - center) @ basis
    _, scaled = fold_transform((unique - center) @ basis, projected)
    return scaled[: len(train_keys)], scaled[len(train_keys) :]


def matrices(train, held, embeddings, sequence, exposures, readout):
    train_keys = [row["construct_id"] for row in train]
    held_keys = [row["construct_id"] for row in held]
    branches = (
        pca_blocks(train_keys, held_keys, embeddings),
        fold_transform(
            np.array([sequence[key] for key in train_keys]),
            np.array([sequence[key] for key in held_keys]),
        ),
        normalized_branches(train, held, exposures),
        normalized_branches(train, held, readout),
    )

    def as_tensor(block):
        if not block.shape[1]:
            block = np.zeros((len(block), 1))
        return torch.tensor(block, dtype=torch.float32)

    return tuple(tuple(as_tensor(block) for block in set_) for set_ in zip(*branches, strict=True))


def tensor_fingerprint(blocks):
    checksum = sha256()
    for tensor in blocks:
        array = tensor.detach().cpu().numpy()
        checksum.update(repr((array.shape, array.dtype.str)).encode("ascii"))
        checksum.update(array.tobytes())
    return checksum.hexdigest()


def label_arrays(train):
    bounds = np.array([label_interval(row) for row in train])
    anchors = np.where(np.isfinite(bounds), bounds, 0)
    anchors = anchors.sum(axis=1) / np.isfinite(bounds).sum(axis=1)
    weights = group_weights(train)
    center = float(np.average(anchors, weights=weights))
    scale = 10 if train[0]["unit"] == "percent" else 1
    lower, upper = torch.tensor((bounds.T - center) / scale, dtype=torch.float32)
    return lower, upper, torch.tensor(weights, dtype=torch.float32), center, scale


def validation_loss(pred, bounds, groups):
    distances = np.abs(pred - np.clip(pred, bounds[:, 0], bounds[:, 1]))
    counts = Counter(groups)
    weight = [1 / (len(counts) * counts[group]) for group in groups]
    return float(distances @ weight)


def fit_model(
    train_x,
    held_x,
    labels,
    learning_rate,
    seed,
    epochs,
    validation=None,
    *,
    device="cpu",
    dropout=0.1,
    embedding_feature_mask=0.0,
):
    torch.manual_seed(seed)
    model = IndependentHead([x.shape[1] for x in train_x], dropout).to(device)
    mask_generator = torch.Generator().manual_seed(seed) if embedding_feature_mask else None
    optimizer = torch.optim.AdamW(model.parameters(), lr=learning_rate, weight_decay=1e-4)
    lower, upper, weights, center, scale = labels
    if device != "cpu":
        train_x = tuple(block.to(device) for block in train_x)
        held_x = tuple(block.to(device) for block in held_x)
        lower, upper, weights = (tensor.to(device) for tensor in (lower, upper, weights))
    best_score, best_epoch = np.inf, 0
    for epoch in range(1, epochs + 1):
        model.train()
        optimizer.zero_grad(set_to_none=True)
        if mask_generator is None:
            training_inputs = train_x
        else:
            embedding, *other_inputs = train_x
            dropped = torch.rand(embedding.shape, generator=mask_generator) < embedding_feature_mask
            training_inputs = (embedding.masked_fill(dropped.to(device), 0), *other_inputs)
        pred = model(*training_inputs)
        residual = pred - torch.minimum(torch.maximum(pred, lower), upper)
        loss = nn.functional.smooth_l1_loss(residual, torch.zeros_like(residual), reduction="none")
        (weights @ loss).backward()
        optimizer.step()
        if validation is None:
            continue
        model.eval()
        with torch.inference_mode():
            prediction = center + scale * model(*held_x).cpu().numpy()
        score = validation_loss(prediction, *validation)
        if score < best_score - 1e-6:
            best_score, best_epoch = score, epoch
        if epoch - best_epoch >= PATIENCE:
            break
    if validation is not None:
        return best_score, best_epoch
    model.eval()
    with torch.inference_mode():
        predictions = center + scale * model(*held_x).cpu().numpy()
    require(np.isfinite(predictions).all(), "Nonfinite independent-head predictions")
    return predictions


def inner_memberships(train, memberships):
    grouped = defaultdict(list)
    for row in train:
        grouped[memberships[row["observation_id"]]["group_id"]].append(row)
    folds = [[] for _ in range(min(4, len(grouped)))]
    groups = [[] for _ in folds]
    for group, rows in sorted(grouped.items(), key=lambda entry: (-len(entry[1]), entry[0])):
        target = min(range(len(folds)), key=lambda idx: len(folds[idx]))
        folds[target].extend(rows)
        groups[target].append(group)
    for index, held in enumerate(folds):
        inner_train = [row for i, fold in enumerate(folds) if i != index for row in fold]
        yield inner_train, held, groups[index]


def select_config(
    train, entries, feature_data, *, device="cpu", dropout=0.1, embedding_feature_mask=0.0
):
    validation_sets = []
    for inner_train, inner_held, held_groups in inner_memberships(train, entries):
        train_x, held_x = matrices(inner_train, inner_held, *feature_data)
        validation = (
            np.array([label_interval(r) for r in inner_held]),
            [entries[r["observation_id"]]["group_id"] for r in inner_held],
        )
        validation_sets.append(
            (train_x, held_x, label_arrays(inner_train), validation, held_groups)
        )
    trials = []
    for lr in LEARNING_RATES:
        scores, best_epochs, group_counts = [], [], []
        for train_x, held_x, labels, validation, held_groups in validation_sets:
            score, epoch = fit_model(
                train_x,
                held_x,
                labels,
                lr,
                SEEDS[0],
                MAX_EPOCHS,
                validation=validation,
                device=device,
                dropout=dropout,
                embedding_feature_mask=embedding_feature_mask,
            )
            scores.append(score)
            best_epochs.append(epoch)
            group_counts.append(len(held_groups))
        trials.append(
            {
                "learning_rate": lr,
                "validation_group_macro_interval_mae": float(
                    np.average(scores, weights=group_counts)
                ),
                "inner_group_scores": scores,
                "inner_best_epochs": best_epochs,
                "train_epochs": int(np.median(best_epochs)),
            }
        )
    return min(trials, key=lambda trial: trial["validation_group_macro_interval_mae"]), trials


def predictions_by_seed(rows, control_rows):
    grouped = defaultdict(list)
    for row in rows:
        grouped[row["protocol"], row["task_id"], row["unit"], row["seed"]].append(row)

    def identify(row):
        return row["fold_id"], row["observation_id"]

    results = []
    for (protocol, task, unit, seed), group in sorted(grouped.items()):
        comparisons = {}
        for method in CONTROL_MODELS:
            lines = [
                control_rows[method][identify(row)]
                for row in group
                if identify(row) in control_rows[method]
            ]
            if len(lines) != len(group):
                continue
            delta = defaultdict(list)
            for new, ref in zip(group, lines, strict=True):
                delta[new["group_id"]].append(interval_distance(new) - interval_distance(ref))
            comparisons[method] = {
                "group_macro": float(np.mean([np.mean(group) for group in delta.values()])),
                "by_group": {
                    str(key): float(np.mean(value)) for key, value in sorted(delta.items())
                },
                "matched_control_pooled": metrics(lines),
                "matched_control_study_macro": by_group(lines, "study_id")["macro"],
            }
        results.append(
            {
                "protocol": protocol,
                "task_id": task,
                "unit": unit,
                "seed": seed,
                "pooled": metrics(group),
                "studies": by_group(group, "study_id"),
                "families": by_group(group, "family_id"),
                "holdout_groups": by_group(group, "group_id"),
                "paired_interval_mae": comparisons,
            }
        )
    return results


def summarize_seed_comparisons(seed_reports):
    buckets = defaultdict(list)
    for row in seed_reports:
        for model, result in row["paired_interval_mae"].items():
            buckets[row["protocol"], row["task_id"], row["unit"], model].append(result)
    output = []
    for (protocol, endpoint, unit, model), items in sorted(buckets.items()):
        keys = sorted(items[0]["by_group"])
        means = np.array([np.mean([row["by_group"][key] for row in items]) for key in keys])
        interval = None
        if len(keys) >= 5:
            rng = np.random.default_rng(20261207)
            sampled = rng.choice(means, size=(2000, len(means)), replace=True).mean(axis=1)
            interval = [float(x) for x in np.quantile(sampled, [0.025, 0.975])]
        output.append(
            {
                "protocol": protocol,
                "task_id": endpoint,
                "unit": unit,
                "control_model": model,
                "seed_count": len(items),
                "independent_groups": len(keys),
                "seed_group_average_delta": float(means.mean()),
                "seed_group_macro_deltas": [result["group_macro"] for result in items],
                "paired_group_bootstrap_95pct": interval,
            }
        )
    return output


def controls(baselines, freeze_digest):
    meta = json.loads((baselines / "development_metrics.json").read_text(encoding="utf-8"))
    path = baselines / "development_predictions.csv"
    require(
        meta["views_manifest_sha256"] == freeze_digest, "Simple controls use another split freeze"
    )
    require(
        digest(path) == meta["prediction_table_sha256"], "Simple control predictions were altered"
    )
    output = defaultdict(dict)
    with path.open(encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle):
            if row["cohort"] == "matched_esm2" and row["model"] in CONTROL_MODELS:
                for key in ("lower", "upper", "prediction"):
                    row[key] = float(row[key]) if row[key] else None
                output[row["model"]][row["fold_id"], row["observation_id"]] = row
    return output, digest(path)


def evaluate(
    views,
    baselines,
    embedding,
    output,
    protocols,
    *,
    device="cpu",
    dropout=0.1,
    embedding_feature_mask=0.0,
    task_id=None,
):
    require(device != "mps" or torch.backends.mps.is_available(), "PyTorch MPS is unavailable")
    started = perf_counter()
    torch.set_num_threads(1)
    torch.use_deterministic_algorithms(True)
    freeze = views / "views_manifest.json"
    meta = json.loads(freeze.read_text(encoding="utf-8"))
    observations = {
        row["observation_id"]: row
        for row in read_table(views, "observations.csv", meta)
        if row["model_eligible"] == "true" and (task_id is None or row["task_id"] == task_id)
    }
    ids = {row["construct_id"] for row in observations.values()}
    chains = {
        row["construct_id"]: json.loads(row["chains_json"])
        for row in read_table(views, "constructs.csv", meta)
        if row["construct_id"] in ids
    }
    cache, provenance = load_embeddings([f"M3={embedding}"])
    pooled = {cid: pool(cid, values, cache, "M3") for cid, values in chains.items()}
    require(
        ids == pooled.keys() and all(value is not None for value in pooled.values()),
        "The full eligible cohort must have ESM-2 150M features",
    )
    require(next(iter(cache["M3"][0][1].values())).shape == (640,), "Expected 640 ESM-2 features")
    control_rows, control_sha = controls(baselines, digest(freeze))
    require(
        all(model in control_rows for model in CONTROL_MODELS), "Simple controls are incomplete"
    )
    exposure, readout = {}, {}
    for oid, row in observations.items():
        exposure[oid], readout[oid] = condition_branches(row)
    feature_data = (
        {cid: vector[0] for cid, vector in pooled.items()},
        {cid: sequence_features(values) for cid, values in chains.items()},
        exposure,
        readout,
    )
    folds = defaultdict(dict)
    for row in read_table(views, "split_manifest.csv", meta):
        if row["protocol"] not in protocols:
            continue
        if row["protocol"] != "same_family_new_variant" and row["identity_threshold_pct"] != "40":
            continue
        if row["assignment"] in ("train", "test"):
            require(row["partition"] == "development", "Independent heads use development data")
            folds[row["protocol"], row["fold_id"]][row["observation_id"]] = row
    require(folds, "No frozen folds for the requested protocols")
    all_predictions, dispositions = [], []
    for (protocol, fold_id), entries in sorted(folds.items()):
        tasks = defaultdict(lambda: {"train": [], "test": []})
        for oid, member in entries.items():
            if oid in observations:
                row = observations[oid]
                tasks[row["task_id"], row["unit"], row["domain"]][member["assignment"]].append(row)
        for (task, unit, domain), selections in sorted(tasks.items()):
            train, held = selections["train"], selections["test"]
            if not held:
                continue

            train_groups = {entries[row["observation_id"]]["group_id"] for row in train}
            held_groups = {entries[row["observation_id"]]["group_id"] for row in held}
            require(not train_groups & held_groups, f"{fold_id}: outer group crosses the split")
            require(
                not ({r["construct_id"] for r in train} & {r["construct_id"] for r in held}),
                f"{fold_id}: outer construct crosses the split",
            )
            scorable = all(entries[r["observation_id"]]["scorable"] == "true" for r in held)
            disposition = {
                "protocol": protocol,
                "fold_id": fold_id,
                "task_id": task,
                "unit": unit,
                "domain": domain,
                "train_rows": len(train),
                "train_groups": len(train_groups),
                "held_rows": len(held),
                "held_groups": len(held_groups),
            }
            dispositions.append(disposition)
            if not scorable:
                disposition["status"] = "not_scorable_in_frozen_manifest"
                continue
            if len(train_groups) < 3:
                disposition["status"] = "insufficient_inner_training_groups"
                continue
            best, trials = select_config(
                train,
                entries,
                feature_data,
                device=device,
                dropout=dropout,
                embedding_feature_mask=embedding_feature_mask,
            )
            disposition["status"] = "scored"
            disposition["config_trials"] = trials
            disposition["chosen_learning_rate"] = best["learning_rate"]
            disposition["training_epochs_selected_by_inner_groups"] = best["train_epochs"]
            train_x, held_x = matrices(train, held, *feature_data)
            labels = label_arrays(train)
            if task_id is not None:
                disposition["held_input_sha256"] = tensor_fingerprint(held_x)
            for seed in SEEDS:
                prediction = fit_model(
                    train_x,
                    held_x,
                    labels,
                    best["learning_rate"],
                    seed,
                    best["train_epochs"],
                    device=device,
                    dropout=dropout,
                    embedding_feature_mask=embedding_feature_mask,
                )
                for observation, value in zip(held, prediction, strict=True):
                    lower, upper = label_interval(observation)
                    oid = observation["observation_id"]
                    reference = control_rows["M1"][fold_id, oid]
                    require(
                        reference["group_id"] == entries[oid]["group_id"],
                        "Simple control is paired to a different development group",
                    )
                    all_predictions.append(
                        {
                            "protocol": protocol,
                            "fold_id": fold_id,
                            "observation_id": oid,
                            "construct_id": observation["construct_id"],
                            "task_id": task,
                            "unit": unit,
                            "study_id": observation["study_id"],
                            "family_id": observation["family_id"],
                            "group_id": entries[oid]["group_id"],
                            "seed": seed,
                            "label_kind": observation["label_kind"],
                            "lower": float(lower) if np.isfinite(lower) else None,
                            "upper": float(upper) if np.isfinite(upper) else None,
                            "prediction": float(value),
                        }
                    )
            if task_id is not None:
                require(
                    tensor_fingerprint(held_x) == disposition["held_input_sha256"],
                    f"{fold_id}: held input changed during training",
                )

    output.mkdir(parents=True, exist_ok=True)
    predictions_path = output / "independent_head_predictions.csv"
    columns = (
        "protocol",
        "fold_id",
        "observation_id",
        "construct_id",
        "task_id",
        "unit",
        "study_id",
        "family_id",
        "group_id",
        "seed",
        "label_kind",
        "lower",
        "upper",
        "prediction",
    )
    with predictions_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, lineterminator="\n")
        writer.writeheader()
        writer.writerows(all_predictions)
    report = predictions_by_seed(all_predictions, control_rows)
    result = {
        "scope": "nested_retrospective_development_validation",
        "views_manifest_sha256": digest(freeze),
        "control_predictions_sha256": control_sha,
        "predictions_sha256": digest(predictions_path),
        "embedding_provenance": provenance,
        "torch_version": torch.__version__,
        "numpy_version": np.__version__,
        "device": device,
        "wall_clock_seconds": perf_counter() - started,
        "threads": 1,
        "protocols": sorted(protocols),
        "configuration": {
            "architecture": "independent endpoint-specific concatenation head",
            "condition_encoder": {"exposure": 32, "readout_and_reference": 16},
            "hidden_width": 32,
            "dropout": dropout,
            "train_embedding_feature_mask": embedding_feature_mask,
            "embedding": "frozen ESM-2 150M; PCA up to 16 PCs in unique training constructs",
            "numeric_transform": "training-fold fit, with separate exposure and readout branches",
            "objective": "group-weighted Huber distance to interval, half-line or exact target",
            "scale": "10 percentage points for percent tasks; one original unit for other tasks",
            "optimizer": "AdamW",
            "weight_decay": 1e-4,
            "learning_rates": LEARNING_RATES,
            "batching": "full batch for small endpoint folds",
            "inner_training_support": "two or more split groups in each training fold",
            "inner_folds": "up to four folds balancing row counts over indivisible split groups",
            "inner_selection": "per candidate minimum inner group macro interval MAE",
            "outer_duration": "median of chosen configuration's inner best epochs",
            "max_epochs": MAX_EPOCHS,
            "patience": PATIENCE,
            "inner_initialization_seed": SEEDS[0],
            "outer_seeds": SEEDS,
            "bootstrap_summary": "mean paired delta over seeds, then resample unique split groups",
        },
        "assessment_counts": dict(Counter(r["status"] for r in dispositions)),
        "assessment_details": dispositions,
        "seed_metrics": report,
        "seed_paired_group_summary": summarize_seed_comparisons(report),
    }
    (output / "independent_head_metrics.json").write_text(
        json.dumps(result, indent=2, ensure_ascii=False, allow_nan=False) + "\n",
        encoding="utf-8",
    )
    print(
        f"{len(all_predictions)} predictions, {len(report)} seed-metric records, "
        f"{result['assessment_counts']}"
    )
    return result, all_predictions


def arm_index(rows):
    indexed = {(row["fold_id"], row["observation_id"], row["seed"]): row for row in rows}
    require(len(indexed) == len(rows) and rows, "Repeated or missing ablation prediction")
    require(
        {r["task_id"] for r in rows} == {PRIMARY_TASK}
        and {r["unit"] for r in rows} == {"percent"}
        and {r["seed"] for r in rows} == set(SEEDS),
        "Ablation endpoint, unit or seeds differ",
    )
    return indexed


def interval_distance(row):
    low = row["lower"] if row["lower"] is not None else -np.inf
    high = row["upper"] if row["upper"] is not None else np.inf
    return abs(row["prediction"] - min(max(row["prediction"], low), high))


def paired_augmentation(arm, reference):
    require(arm.keys() == reference.keys(), "Ablation arms scored different held rows or seeds")
    groups = defaultdict(list)
    seed_groups = defaultdict(lambda: defaultdict(list))
    invariant_fields = ("task_id", "unit", "group_id", "label_kind", "lower", "upper")
    for key, row in arm.items():
        control = reference[key]
        require(
            all(row[field] == control[field] for field in invariant_fields),
            "Ablation arms use mismatched labels or held groups",
        )
        group, seed = row["group_id"], row["seed"]
        delta = interval_distance(row) - interval_distance(control)
        groups[group].append(delta)
        seed_groups[seed][group].append(delta)
    effects = np.array([np.mean(values) for _, values in sorted(groups.items())])
    interval = None
    if len(effects) >= 5:
        draws = np.random.default_rng(20261207).choice(
            effects,
            size=(2000, len(effects)),
            replace=True,
        )
        interval = list(map(float, np.quantile(draws.mean(axis=1), [0.025, 0.975])))
    return {
        "independent_held_groups": len(effects),
        "matched_predictions": len(arm),
        "group_macro_delta_pp": float(effects.mean()),
        "group_bootstrap_95pct_pp": interval,
        "group_deltas_pp": {
            group: float(np.mean(values)) for group, values in sorted(groups.items())
        },
        "seed_group_macro_deltas_pp": {
            seed: float(np.mean([np.mean(values) for values in grouped.values()]))
            for seed, grouped in sorted(seed_groups.items())
        },
    }


def augmentation_ablation(views, baselines, embedding, output, *, device="cpu"):
    arms, indexed = {}, {}
    held_inputs = None
    for name, (dropout, feature_mask) in AUGMENTATION_ARMS.items():
        arm_path = output / name
        summary, rows = evaluate(
            views,
            baselines,
            embedding,
            arm_path,
            {"joint_strict"},
            device=device,
            dropout=dropout,
            embedding_feature_mask=feature_mask,
            task_id=PRIMARY_TASK,
        )
        indexed[name] = arm_index(rows)
        fingerprints = {
            row["fold_id"]: row["held_input_sha256"]
            for row in summary["assessment_details"]
            if row["status"] == "scored"
        }
        if held_inputs is None:
            held_inputs = fingerprints
        require(held_inputs == fingerprints, "Ablation arms transformed different held inputs")
        seed_metrics = summary["seed_metrics"]
        study_mae = {
            row["seed"]: row["studies"]["macro"]["interval_distance_mae"]["value"]
            for row in seed_metrics
        }
        arms[name] = {
            "dropout": dropout,
            "train_embedding_feature_mask": feature_mask,
            "predictions": len(rows),
            "mean_study_macro_interval_mae_pp": float(np.mean(list(study_mae.values()))),
            "mean_group_macro_interval_mae_pp": float(
                np.mean(
                    [
                        row["holdout_groups"]["macro"]["interval_distance_mae"]["value"]
                        for row in seed_metrics
                    ]
                )
            ),
            "mean_pooled_interval_mae_pp": float(
                np.mean([row["pooled"]["interval_distance_mae"] for row in seed_metrics])
            ),
            "individual_seed_study_macro_interval_mae_pp": study_mae,
            "input_views_manifest_sha256": summary["views_manifest_sha256"],
            "predictions_sha256": summary["predictions_sha256"],
            "metrics_sha256": digest(arm_path / "independent_head_metrics.json"),
        }
    names = list(AUGMENTATION_ARMS)
    comparisons = []
    for arm, reference in ((names[1], names[0]), (names[2], names[1]), (names[2], names[0])):
        comparisons.append(
            {
                "arm": arm,
                "reference": reference,
                **paired_augmentation(indexed[arm], indexed[reference]),
            }
        )
    exemplar = next(iter(indexed.values())).values()
    report = {
        "scope": "retrospective_development_augmentation_ablation",
        "training_script_sha256": digest(Path(__file__)),
        "endpoint": PRIMARY_TASK,
        "unit": "percent",
        "error_unit": "percentage_points",
        "device": device,
        "protocol": "joint_strict",
        "identity_threshold_pct": 40,
        "seeds": SEEDS,
        "unique_held_observations": len({r["observation_id"] for r in exemplar}),
        "held_studies": len({r["study_id"] for r in exemplar}),
        "held_groups": len({r["group_id"] for r in exemplar}),
        "held_input_sha256_by_fold": held_inputs,
        "added_label_rows": 0,
        "evaluation": {
            "pairing": "same frozen held cases, connected groups, endpoint and five seeds",
            "optimization": "shared nested search and training budget, fitted separately per arm",
            "dropout": "hidden-layer dropout during fitting",
            "embedding_mask": "training-only Bernoulli zero mask after fold-fitted embedding PCA",
            "seed_stream": "mask RNG independent from initialization and network dropout",
            "held_inputs": "original held observations with training-fold preprocessing",
            "bootstrap": "2000 paired resamples of the five groups after averaging over seeds",
        },
        "arms": arms,
        "paired_deltas": comparisons,
    }
    (output / "augmentation_ablation.json").write_text(
        json.dumps(report, indent=2, allow_nan=False) + "\n",
        encoding="utf-8",
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("views", type=Path)
    parser.add_argument("baselines", type=Path)
    parser.add_argument("embedding", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--protocol", action="append")
    parser.add_argument("--device", choices=("cpu", "mps"), default="cpu")
    parser.add_argument("--augmentation-ablation", action="store_true")
    args = parser.parse_args()
    if args.augmentation_ablation:
        if args.protocol and set(args.protocol) != {"joint_strict"}:
            parser.error("--augmentation-ablation uses the primary joint_strict folds")
        augmentation_ablation(
            args.views,
            args.baselines,
            args.embedding,
            args.output,
            device=args.device,
        )
    else:
        evaluate(
            args.views,
            args.baselines,
            args.embedding,
            args.output,
            set(args.protocol or ("joint_strict",)),
            device=args.device,
        )
