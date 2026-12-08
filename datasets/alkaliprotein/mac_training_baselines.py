"""Score interval-aware alkali baselines on the frozen retrospective development folds."""

import argparse
import csv
import json
import math
from collections import Counter, defaultdict
from itertools import combinations
from pathlib import Path

import numpy as np
from build_report_views import digest
from verify_dataset import require

AMINO_ACIDS = "ACDEFGHIKLMNPQRSTVWY"
LOCAL_MOTIFS = ("NG", "NS", "NT", "DG", "DS", "DP", "QP", "CC", "DE", "KR")
EXPOSURE_COLUMNS = (
    ("exposure_ph", False),
    ("exposure_alkali_molar", True),
    ("exposure_temperature_c", False),
    ("exposure_duration_h", True),
    ("exposure_cycles", True),
)
EXPOSURE_DETAILS = (
    ("buffer_molar", True),
    ("duration_min_h", True),
    ("duration_max_h", True),
    ("temperature_min_c", False),
    ("temperature_max_c", False),
    ("cycles_min", True),
    ("cycles_max", True),
    ("program_cycles", True),
    ("minutes_per_cycle", True),
    ("cumulative_contact_h", True),
    ("cycle_equivalents", True),
    ("calcium_added_mm", True),
    ("ligand_loading_mg_ml", True),
    ("flow_velocity_cm_h", True),
)
READOUT_ALIASES = (
    (("assay_ph", "retest_ph", "ph"), False),
    (("assay_temperature_c", "retest_temperature_c", "temperature_c"), False),
    (("assay_duration_h", "retest_duration_h"), True),
    (("recovery_duration_h", "recovery_h", "storage_after_neutralization_h"), True),
    (("recovery_temperature_c", "storage_temperature_c"), False),
    (("breakthrough_pct",), False),
    (("residence_min",), True),
    (("target_mg_ml",), True),
)
CHALLENGE_COMPONENTS = (
    "borate",
    "carbonate",
    "phosphate",
    "glycine",
    "tris",
    "caps",
    "hepes",
    "calcium",
    "chloride",
    "tween",
    "sds",
    "peroxide",
    "silica",
    "agarose",
    "detergent",
    "protease",
)
CHAIN_ROLES = ("heavy", "light", "A", "B", "assayed_enzyme", "affinity_ligand")
EPHOD_MODELS = frozenset(("M4", "M5", "M6"))
LOCAL_MODELS = frozenset(("M3", "M3_35M"))
STRUCTURE_MODELS = frozenset(("M7", "M8"))
STRUCTURE_QUALITY_FIELDS = ["coord_coverage", "ca_coverage"]


def read_table(directory, filename, manifest):
    entry = manifest["tables"][filename]
    path = directory / filename
    require(digest(path) == entry["sha256"], f"{filename}: freeze checksum differs")
    with path.open(encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle))
    require(len(rows) == entry["rows"], f"{filename}: freeze row count differs")
    return rows


def number(value, logarithmic=False):
    if value is None or value == "":
        return float("nan")
    value = float(value)
    require(math.isfinite(value), f"Nonfinite input: {value}")
    if logarithmic:
        require(value >= 0, f"Negative duration, concentration or count: {value}")
        return math.log1p(value)
    return value


def conditions(row):
    exposure = json.loads(row["exposure_metadata_json"] or "{}")
    readout = json.loads(row["readout_protocol_json"] or "{}")
    nums = [number(row.get(key), logged) for key, logged in EXPOSURE_COLUMNS]
    nums.extend(number(exposure.get(key), logged) for key, logged in EXPOSURE_DETAILS)
    for aliases, logged in READOUT_ALIASES:
        value = next((readout[key] for key in aliases if readout.get(key) not in (None, "")), None)
        nums.append(number(value, logged))
    formulations = " ".join(
        str(exposure.get(key) or "") for key in ("buffer", "matrix", "additives", "formulation")
    ).casefold()
    nums.extend(
        float(component in formulations) if formulations.strip() else float("nan")
        for component in CHALLENGE_COMPONENTS
    )
    # Free-text protocol narratives and identifiers can encode the source or outcome.
    categories = (
        row["denominator"],
        row["exposure_alkali"].casefold(),
        exposure.get("challenge_type") or "",
        exposure.get("reported_exposure_mode") or "",
        readout.get("assay_format") or "",
    )
    return nums, categories


def sequence_features(chains):
    weight = 0
    counts = Counter()
    motifs = Counter()
    role_counts = Counter()
    longest = total_copies = 0
    copy_known = True
    for chain in chains:
        seq = chain["sequence"]
        copies = int(chain.get("copy_number") or 1)
        require(copies >= 1 and seq, "Sequence features require nonempty verified chains")
        copy_known &= bool(chain.get("copy_number"))
        total_copies += copies
        weight += len(seq) * copies
        longest = max(longest, len(seq))
        role_counts[chain["chain_role"]] += copies
        counts.update({aa: n * copies for aa, n in Counter(seq).items()})
        motifs.update(
            {
                motif: copies * sum(seq.startswith(motif, i) for i in range(len(seq) - 1))
                for motif in LOCAL_MOTIFS
            }
        )
    fractions = [counts[a] / weight for a in AMINO_ACIDS]
    fractions += [sum(counts[a] for a in aas) / weight for aas in ("DE", "KR", "H", "AVILMFWY")]
    fractions += [(sum(counts[a] for a in "KR") - sum(counts[a] for a in "DE")) / weight]
    return [
        math.log1p(weight),
        math.log1p(longest),
        len(chains),
        total_copies,
        float(copy_known),
        *(role_counts[role] for role in CHAIN_ROLES),
        *fractions,
        *(motifs[motif] / weight for motif in LOCAL_MOTIFS),
    ]


def fold_transform(train, held, train_categories=None, held_categories=None, *, scale_floor=0.0):
    state = fit_transform_state(train, train_categories, scale_floor=scale_floor)
    return transform(train, train_categories, state), transform(held, held_categories, state)


def transform_columns(values, categories, state):
    values = values[:, np.asarray(state["observed"], dtype=bool)]
    missing = ~np.isfinite(values)
    values = np.column_stack(
        (
            np.where(missing, state["imputation"], values),
            missing[:, np.asarray(state["missing_indicators"], dtype=bool)],
        )
    )
    if state["category_levels"]:
        for column, levels in zip(
            zip(*categories, strict=True), state["category_levels"], strict=True
        ):
            values = np.column_stack(
                (values, [[value == level for level in levels] for value in column])
            )
    return values


def fit_transform_state(train, categories=None, *, scale_floor=0.0):
    """Build a serializable transform from training rows only."""
    observed = np.isfinite(train).any(axis=0)
    selected = train[:, observed]
    state = {
        "observed": observed.tolist(),
        "imputation": np.nanmean(selected, axis=0).tolist(),
        "missing_indicators": (~np.isfinite(selected)).any(axis=0).tolist(),
        "category_levels": (
            [sorted(set(column) - {""}) for column in zip(*categories, strict=True)]
            if categories
            else []
        ),
    }
    design = transform_columns(train, categories, state)
    center, spread = design.mean(axis=0), design.std(axis=0)
    keep = spread > 1e-8
    divisor = np.maximum(spread[keep], scale_floor) * np.sqrt(max(1, int(keep.sum())))
    return dict(state, keep=keep.tolist(), center=center[keep].tolist(), divisor=divisor.tolist())


def transform(values, categories, state):
    design = transform_columns(values, categories, state)
    return (design[:, np.asarray(state["keep"], dtype=bool)] - state["center"]) / state["divisor"]


def label_interval(row):
    kind = row["label_kind"]
    if kind == "point":
        return (float(row["value"]),) * 2
    lower = -np.inf if not row["lower"] else float(row["lower"])
    upper = np.inf if not row["upper"] else float(row["upper"])
    require(
        kind in {"interval", "left_censored", "right_censored"} and lower <= upper,
        f"Invalid bound for {row['observation_id']}",
    )
    return lower, upper


def group_weights(rows):
    """Equalize study weight, then construct weight within each study."""
    groups = defaultdict(Counter)
    for row in rows:
        groups[row["study_id"]][row["construct_id"]] += 1
    return np.array(
        [
            1
            / (
                len(groups)
                * len(groups[row["study_id"]])
                * groups[row["study_id"]][row["construct_id"]]
            )
            for row in rows
        ]
    )


def kernel_coordinates(train, held):
    def gaussian(a, b):
        d2 = (a * a).sum(axis=1, keepdims=True) + (b * b).sum(axis=1) - 2 * (a @ b.T)
        return np.exp(-np.maximum(d2, 0) / 2)

    values, vectors = np.linalg.eigh(gaussian(train, train))
    keep = values > 1e-8
    roots = np.sqrt(values[keep])
    vectors = vectors[:, keep]
    return vectors * roots, gaussian(held, train) @ (vectors / roots)


def fit(train, held, bounds, weights, unit, nonlinear=False):
    """Minimize Huber loss on the distance to each observed value, interval or half-line."""
    if nonlinear:
        train, held = kernel_coordinates(train, held)
    coef, center, scale = fit_linear_parameters(train, bounds, weights, unit)
    return apply_linear_parameters(held, coef, center, scale)


def apply_linear_parameters(values, coef, center, scale):
    design = np.column_stack((np.ones(len(values)), values))
    return center + (design @ coef) * scale


def fit_linear_parameters(train, bounds, weights, unit):
    x = np.column_stack((np.ones(len(train)), train))
    penalty = np.full(x.shape[1], 0.05)
    penalty[0] = 0
    finite_low = np.isfinite(bounds[:, 0])
    finite_high = np.isfinite(bounds[:, 1])
    anchors = np.zeros(len(bounds))
    both = finite_low & finite_high
    anchors[both] = bounds[both].mean(axis=1)
    anchors[finite_low & ~both] = bounds[finite_low & ~both, 0]
    anchors[finite_high & ~both] = bounds[finite_high & ~both, 1]
    center = np.average(anchors, weights=weights)
    # Units are fixed by task. The point of a one-sided interval is used for initialization only.
    scale = 10.0 if unit == "percent" else 1.0
    bounds = (bounds - center) / scale
    coef = np.zeros(x.shape[1])
    accelerated = coef.copy()
    weighted_x = x * np.sqrt(weights[:, None])
    lipschitz = np.linalg.eigvalsh(weighted_x @ weighted_x.T)[-1] + penalty.max()
    momentum = 1.0
    for _ in range(2500):
        current = x @ accelerated
        residual = current - np.clip(current, bounds[:, 0], bounds[:, 1])
        gradient = x.T @ (weights * np.clip(residual, -1, 1)) + penalty * accelerated
        updated = accelerated - gradient / lipschitz
        if np.linalg.norm(updated - coef) < 1e-7 and np.linalg.norm(gradient) < 1e-6:
            coef = updated
            break
        next_momentum = (1 + np.sqrt(1 + 4 * momentum**2)) / 2
        accelerated = updated + (momentum - 1) / next_momentum * (updated - coef)
        coef, momentum = updated, next_momentum
    return coef, float(center), scale


def load_embeddings(items):
    by_model = defaultdict(list)
    provenance = defaultdict(list)
    for item in items:
        name, sep, filename = item.partition("=")
        require(
            sep and name in LOCAL_MODELS | EPHOD_MODELS | STRUCTURE_MODELS,
            f"Invalid embedding argument {item!r}; use M3=/path/cache.npz",
        )
        path = Path(filename)
        meta_path = path.with_suffix(path.suffix + ".json")
        meta = json.loads(meta_path.read_text(encoding="utf-8"))
        require(meta["npz_sha256"] == digest(path), f"{path}: embedding checksum differs")
        with np.load(path, allow_pickle=False) as store:
            key = "construct_id" if "construct_id" in store else "sequence_sha256"
            require(
                key != "construct_id" or name in STRUCTURE_MODELS,
                f"{path}: construct cache must belong to a structure model",
            )
            identifiers, vectors = store[key], store["embeddings"]
        require(
            vectors.ndim == 2
            and vectors.shape[1] > 0
            and identifiers.ndim == 1
            and len(identifiers) == len(vectors)
            and len(set(identifiers)) == len(identifiers)
            and np.isfinite(vectors).all(),
            f"{path}: invalid embeddings",
        )
        by_model[name].append((key, dict(zip(identifiers, vectors, strict=True))))
        provenance[name].append({"file": str(path.resolve()), "join_key": key, "cache": meta})
    return dict(by_model), dict(provenance)


def pool(construct_id, chains, models, model):
    if model in EPHOD_MODELS and (
        len(chains) != 1
        or int(chains[0].get("copy_number") or 1) != 1
        or len(chains[0]["sequence"]) > 1022
    ):
        return None
    if len(chains) > 1 and not all(c.get("copy_number") for c in chains):
        return None
    weights = [len(c["sequence"]) * int(c.get("copy_number") or 1) for c in chains]
    blocks = []
    for key, cache in models[model]:
        if key == "construct_id":
            if construct_id not in cache:
                return None
            blocks.append(cache[construct_id])
            continue
        if any(c["sequence_sha256"] not in cache for c in chains):
            return None
        blocks.append(
            np.average([cache[c["sequence_sha256"]] for c in chains], axis=0, weights=weights)
        )
    return blocks


def predictions(train, held, chains, embeddings, *, structure_quality_floors=None):
    train_conditions, train_categories = zip(*(conditions(row) for row in train), strict=True)
    held_conditions, held_categories = zip(*(conditions(row) for row in held), strict=True)
    exposure = fold_transform(
        np.array(train_conditions),
        np.array(held_conditions),
        train_categories,
        held_categories,
    )
    sequence = fold_transform(
        np.array([sequence_features(chains[row["construct_id"]]) for row in train]),
        np.array([sequence_features(chains[row["construct_id"]]) for row in held]),
    )
    designs = {
        "M0": (np.zeros((len(train), 0)), np.zeros((len(held), 0))),
        "M1": exposure,
        "M2_sequence_only": sequence,
        "M2": tuple(np.column_stack(blocks) for blocks in zip(exposure, sequence, strict=True)),
    }
    for model, cache in embeddings.items():
        train_blocks = zip(*(cache[row["construct_id"]] for row in train), strict=True)
        held_blocks = zip(*(cache[row["construct_id"]] for row in held), strict=True)
        pooled = [
            fold_transform(
                np.array(a),
                np.array(b),
                scale_floor=(structure_quality_floors or {}).get((model, index), 0.0),
            )
            for index, (a, b) in enumerate(zip(train_blocks, held_blocks, strict=True))
        ]
        designs[model] = tuple(
            np.column_stack(blocks) for blocks in zip(exposure, *pooled, strict=True)
        )
    bounds = np.array([label_interval(row) for row in train])
    weights, unit = group_weights(train), train[0]["unit"]
    for model, (train_x, held_x) in designs.items():
        yield model, fit(train_x, held_x, bounds, weights, unit)
        if model in {"M1", "M2", "M3", "M3_35M"}:
            yield f"{model}_rbf", fit(train_x, held_x, bounds, weights, unit, nonlinear=True)


def ranked(values):
    _, inverse, counts = np.unique(values, return_inverse=True, return_counts=True)
    return (np.cumsum(counts) - (counts - 1) / 2)[inverse]


def metrics(rows):
    p = np.array([r["prediction"] for r in rows])
    lower = np.array([r["lower"] if r["lower"] is not None else -np.inf for r in rows])
    upper = np.array([r["upper"] if r["upper"] is not None else np.inf for r in rows])
    distances = p - np.clip(p, lower, upper)
    exact = np.array([r["label_kind"] == "point" for r in rows], dtype=bool)
    err = p[exact] - lower[exact]
    spearman = None
    if len(err) >= 3 and len(np.unique(p[exact])) > 1 and len(np.unique(lower[exact])) > 1:
        spearman = float(np.corrcoef(ranked(p[exact]), ranked(lower[exact]))[0, 1])
    return {
        "rows": len(rows),
        "independent_groups": len({r["group_id"] for r in rows}),
        "constructs": len({r["construct_id"] for r in rows}),
        "studies": len({r["study_id"] for r in rows}),
        "families": len({r["family_id"] for r in rows}),
        "point_rows": int(exact.sum()),
        "interval_distance_mae": float(np.abs(distances).mean()),
        "interval_distance_rmse": float(np.sqrt((distances**2).mean())),
        "point_mae": float(np.abs(err).mean()) if len(err) else None,
        "point_rmse": float(np.sqrt((err**2).mean())) if len(err) else None,
        "point_spearman": spearman,
    }


def by_group(rows, column):
    groups = defaultdict(list)
    for row in rows:
        groups[row[column]].append(row)
    values = {key: metrics(group) for key, group in sorted(groups.items()) if key}
    macro = {}
    for key in (
        "interval_distance_mae",
        "interval_distance_rmse",
        "point_mae",
        "point_rmse",
        "point_spearman",
    ):
        available = [result[key] for result in values.values() if result[key] is not None]
        macro[key] = {
            "value": float(np.mean(available)) if available else None,
            "groups": len(available),
        }
    return {"macro": macro, "groups": values}


def paired_mae(rows, baseline):
    references = {(r["fold_id"], r["observation_id"]): r for r in baseline}
    groups = defaultdict(list)
    for row in rows:
        base = references[(row["fold_id"], row["observation_id"])]
        lo = row["lower"] if row["lower"] is not None else -np.inf
        hi = row["upper"] if row["upper"] is not None else np.inf

        predicted, reference = row["prediction"], base["prediction"]
        delta = abs(predicted - min(max(predicted, lo), hi))
        delta -= abs(reference - min(max(reference, lo), hi))
        groups[row["group_id"]].append(delta)
    values = np.array([np.mean(delta) for _, delta in sorted(groups.items())])
    interval = None
    if len(values) >= 5:
        rng = np.random.default_rng(20261207)
        sampled = rng.choice(values, size=(2000, len(values)), replace=True).mean(axis=1)
        interval = [float(value) for value in np.percentile(sampled, [2.5, 97.5])]
    return {
        "group_macro_mae_difference": float(values.mean()),
        "independent_groups": len(values),
        "group_bootstrap_95pct": interval,
    }


def matched_variants(rows, observations):
    groups = defaultdict(lambda: defaultdict(list))
    for row in rows:
        original = observations[row["observation_id"]]
        if original["parent_id"]:
            key = (
                row["fold_id"],
                original["study_id"],
                original["parent_id"],
                original["exposure_id"],
                original["readout_id"],
                original["denominator"],
            )
            groups[key][original["construct_id"]].append(row)
    differences, rankings = [], []
    for constructs in groups.values():
        unambiguous = [members[0] for members in constructs.values() if len(members) == 1]
        for left, right in combinations(unambiguous, 2):
            predicted = left["prediction"] - right["prediction"]
            left_lo, left_hi = label_interval(observations[left["observation_id"]])
            right_lo, right_hi = label_interval(observations[right["observation_id"]])
            lo, hi = left_lo - right_hi, left_hi - right_lo
            differences.append(abs(predicted - min(max(predicted, lo), hi)))
            if lo > 0 or hi < 0:
                correct = predicted > 0 if lo > 0 else predicted < 0
                rankings.append(0.5 if predicted == 0 else float(correct))
    return {
        "pairs": len(differences),
        "interval_distance_mae_of_difference": float(np.mean(differences)) if differences else None,
        "bound_resolved_rank_pairs": len(rankings),
        "ranking_accuracy": float(np.mean(rankings)) if rankings else None,
    }


def summarize(prediction_rows, comparisons, observations):
    models = defaultdict(list)
    for row in prediction_rows:
        key = tuple(row[field] for field in ("protocol", "cohort", "task_id", "unit", "model"))
        models[key].append(row)
    output = []
    for (protocol, cohort, task, unit, model), rows in sorted(models.items()):
        best_reference = comparisons.get(model, "M1")
        baseline = models.get((protocol, cohort, task, unit, best_reference))
        unique_rows = {(row["fold_id"], row["observation_id"]) for row in rows}
        require(
            len(unique_rows) == len(rows),
            f"{protocol}/{cohort}/{task}/{model}: repeated predictions",
        )
        output.append(
            {
                "protocol": protocol,
                "cohort": cohort,
                "task_id": task,
                "unit": unit,
                "model": model,
                "validation_folds": len({r["fold_id"] for r in rows}),
                "pooled": metrics(rows),
                "research": by_group(rows, "study_id"),
                "family": by_group(rows, "family_id"),
                "fold_groups": by_group(rows, "group_id"),
                "within_fold_matched_variants": matched_variants(rows, observations),
                "paired_interval_mae": {
                    "reference": best_reference,
                    **paired_mae(rows, baseline),
                }
                if baseline and best_reference != model
                else None,
            }
        )
    return output


def evaluate(views, output, embedding_items, threshold, protocols, *, quality_scale_floor=0.0):
    meta = json.loads((views / "views_manifest.json").read_text(encoding="utf-8"))
    rows = read_table(views, "observations.csv", meta)
    observations = {r["observation_id"]: r for r in rows if r["model_eligible"] == "true"}
    construct_ids = {r["construct_id"] for r in observations.values()}
    chains = {
        r["construct_id"]: json.loads(r["chains_json"])
        for r in read_table(views, "constructs.csv", meta)
        if r["construct_id"] in construct_ids
    }
    require(
        chains.keys() == construct_ids and all(chains.values()),
        "Eligible observations require at least one verified chain",
    )
    raw_embeddings, provenance = load_embeddings(embedding_items)
    require(0 <= quality_scale_floor <= 1, "Coverage spread floor must be between zero and one")
    quality_floors = {
        (model, index): quality_scale_floor
        for model in STRUCTURE_MODELS & provenance.keys()
        for index, cache in enumerate(provenance[model])
        if cache["cache"].get("feature_names") == STRUCTURE_QUALITY_FIELDS
    }
    require(
        not quality_scale_floor or quality_floors,
        "The coverage spread floor requires a recognized structure-quality cache",
    )
    pooled = {
        model: {cid: pool(cid, chains[cid], raw_embeddings, model) for cid in sorted(chains)}
        for model in raw_embeddings
    }
    cohorts = {"all_eligible": {}}
    local_models = {k: v for k, v in pooled.items() if k in LOCAL_MODELS}
    if local_models:
        cohorts["matched_esm2"] = local_models
    ephod_models = {k: v for k, v in pooled.items() if k in EPHOD_MODELS}
    if ephod_models:
        cohorts["matched_ephod"] = {**ephod_models, **local_models}
    structure_models = {k: v for k, v in pooled.items() if k in STRUCTURE_MODELS}
    if structure_models:
        cohorts["matched_structure"] = {**structure_models, **local_models}
    folds = defaultdict(list)
    for fold_row in read_table(views, "split_manifest.csv", meta):
        if (
            fold_row["protocol"] == "snapshot_partition"
            or fold_row["protocol"] != "same_family_new_variant"
            and fold_row["identity_threshold_pct"] != str(threshold)
            or protocols
            and fold_row["protocol"] not in protocols
        ):
            continue
        key = (fold_row["protocol"], fold_row["fold_id"])
        folds[key].append(fold_row)
    require(folds, f"No frozen development folds found for identity {threshold}%")

    all_predictions, dispositions = [], []
    for (protocol, fold_id), memberships in sorted(folds.items()):
        entries = {r["observation_id"]: r for r in memberships}
        grouped = defaultdict(lambda: {"train": [], "test": []})
        for membership in memberships:
            oid = membership["observation_id"]
            assignment = membership["assignment"]
            if oid in observations and assignment in ("train", "test"):
                require(
                    membership.get("partition") in (None, "", "development"),
                    "This runner only accepts historical development rows",
                )
                observation = observations[oid]
                key = (observation["task_id"], observation["unit"], observation["domain"])
                grouped[key][assignment].append(observation)

        for (task, unit, domain), parts in sorted(grouped.items()):
            if not parts["test"]:
                continue
            for cohort, caches in cohorts.items():
                selected = {
                    side: [
                        r
                        for r in members
                        if all(cache[r["construct_id"]] is not None for cache in caches.values())
                    ]
                    for side, members in parts.items()
                }
                train, held = selected["train"], selected["test"]
                train_ids = {r["construct_id"] for r in train}
                held_ids = {r["construct_id"] for r in held}
                require(
                    not train_ids & held_ids, f"{fold_id}: construct crosses the development fold"
                )
                train_groups = {entries[r["observation_id"]]["group_id"] for r in train}
                held_groups = {entries[r["observation_id"]]["group_id"] for r in held}
                require("" not in train_groups | held_groups, f"{fold_id}: missing fold group")
                require(
                    not train_groups & held_groups, f"{fold_id}: validation group also in train"
                )
                train_studies = len({r["study_id"] for r in train})
                result = {
                    "protocol": protocol,
                    "fold_id": fold_id,
                    "cohort": cohort,
                    "task_id": task,
                    "unit": unit,
                    "domain": domain,
                    "held_out": memberships[0]["held_out"],
                    "train_rows": len(train),
                    "held_rows": len(held),
                    "train_coverage": [len(train), len(parts["train"])],
                    "held_coverage": [len(held), len(parts["test"])],
                    "train_studies": train_studies,
                    "train_groups": len(train_groups),
                    "held_groups": len(held_groups),
                    "status": "scored",
                }
                dispositions.append(result)
                if not held:
                    result["status"] = "held_rows_uncovered"
                    continue
                if protocol != "same_family_new_variant" and train_studies < 2:
                    result["status"] = "fewer_than_two_training_studies"
                    continue
                if len(train_groups) < 2:
                    result["status"] = "fewer_than_two_training_groups"
                    continue
                for model, values in predictions(
                    train,
                    held,
                    chains,
                    caches,
                    structure_quality_floors=quality_floors,
                ):
                    require(np.isfinite(values).all(), f"{fold_id}: nonfinite {model} prediction")
                    for row, value in zip(held, values, strict=True):
                        lower, upper = label_interval(row)
                        all_predictions.append(
                            {
                                "protocol": protocol,
                                "fold_id": fold_id,
                                "cohort": cohort,
                                "model": model,
                                "task_id": task,
                                "unit": unit,
                                "observation_id": row["observation_id"],
                                "construct_id": row["construct_id"],
                                "study_id": row["study_id"],
                                "family_id": row["family_id"],
                                "group_id": entries[row["observation_id"]]["group_id"],
                                "label_kind": row["label_kind"],
                                "lower": float(lower) if np.isfinite(lower) else None,
                                "upper": float(upper) if np.isfinite(upper) else None,
                                "prediction": float(value),
                            }
                        )
    comparisons = {
        "M0": "M0",
        "M1_rbf": "M1",
        "M2_rbf": "M1_rbf",
        "M3": "M1",
        "M3_rbf": "M1_rbf",
        "M5": "M4",
        "M6": "M4",
        "M7": "M3",
        "M8": "M7",
    }
    summary = summarize(all_predictions, comparisons, observations)
    output.mkdir(parents=True, exist_ok=True)
    fields = (
        "protocol",
        "fold_id",
        "cohort",
        "model",
        "task_id",
        "unit",
        "observation_id",
        "construct_id",
        "study_id",
        "family_id",
        "group_id",
        "label_kind",
        "lower",
        "upper",
        "prediction",
    )
    prediction_path = output / "development_predictions.csv"
    with prediction_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(all_predictions)
    report = {
        "views_manifest_sha256": digest(views / "views_manifest.json"),
        "snapshot_manifest_sha256": meta["snapshot_manifest_sha256"],
        "prediction_table_sha256": digest(prediction_path),
        "identity_threshold_pct": threshold,
        "scope": "retrospective_development_validation",
        "numpy_version": np.__version__,
        "eligible_rows": len(observations),
        "evaluated_tasks": sorted({r["task_id"] for r in all_predictions}),
        "model_cache_provenance": provenance,
        "model_specification": {
            "M0": "training-only Huber location constant",
            "M1": "exposure and readout conditions plus the reference, using interval Huber ridge",
            "M2_sequence_only": "composition, length, local sequence and chain features",
            "M2": "M1 plus sequence-only features",
            "M3": "M1 plus raw pooled frozen ESM-2 150M vectors",
            "M3_35M": "M1 plus raw pooled frozen ESM-2 35M vectors",
            "M4": "M1 plus ESM-1v frozen vector",
            "M5": "M4 plus EpHod predicted pHopt scalar",
            "M6": "M1 plus frozen EpHod RLATtr vector",
            "M7": "M3 plus structural quality features",
            "M8": "M7 plus structural geometry features",
            "rbf_variants": "Gaussian interaction kernel with the same interval Huber objective",
        },
        "evaluation": {
            "eligibility": "model_eligible from frozen views",
            "train_weights": "equal per study, then equal per construct within study",
            "support_floor": "two fold groups; for transfer, also two training studies",
            "huber_scale": "10 percentage points for percent endpoints; 1 unit otherwise",
            "regularization": "fixed at 0.05 on scaled coefficients outside the intercept",
            "kernel": "Gaussian using unit width in standardized features, fixed before evaluation",
            "groups": "per protocol, read from the frozen training split manifest",
            "point_metrics": "original point rows; Spearman needs three nonconstant pairs",
            "interval_metrics": "distance to the interval, zero inside it",
            "interval_error_unit": "percentage points for percent tasks, native units elsewhere",
            "bootstrap": "2,000 paired resamples from five or more validation groups",
            "readout": "numeric structured fields only; narrative protocols retained in the views",
            "source_ids": "used for weighting, split audit and reporting",
            "fit": "training-fold imputation, standardization and categorical vocabularies",
            "missing_embedding": "matched cohorts require all relevant cache joins and copy counts",
            "ephod_scope": "cache match, one copy of a single chain, up to 1022 residues",
        },
        "disposition_counts": dict(Counter(row["status"] for row in dispositions)),
        "folds": dispositions,
        "metrics": summary,
    }
    if quality_scale_floor:
        report["evaluation"]["structure_quality_scale_floor"] = quality_scale_floor
    (output / "development_metrics.json").write_text(
        json.dumps(report, ensure_ascii=False, indent=2, allow_nan=False) + "\n",
        encoding="utf-8",
    )
    print(
        f"{len(observations)} eligible observations, {len(all_predictions)} predictions, "
        f"{len(summary)} metric records across {len(folds)} frozen folds"
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("views", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--identity", type=int, default=40)
    parser.add_argument("--protocol", action="append", default=[])
    parser.add_argument("--embedding", action="append", default=[], metavar="MODEL=CACHE.npz")
    parser.add_argument(
        "--structure-quality-scale-floor",
        type=float,
        default=0.0,
        help="Secondary sensitivity: minimum train-fold SD for coverage fractions",
    )
    args = parser.parse_args()
    evaluate(
        args.views,
        args.output,
        args.embedding,
        args.identity,
        args.protocol,
        quality_scale_floor=args.structure_quality_scale_floor,
    )
