"""Compare up to eight fixed optimization rounds in nested, frozen assay folds."""

import argparse
import csv
import json
import re
from collections import Counter, defaultdict
from dataclasses import asdict, dataclass
from pathlib import Path

import numpy as np
from build_dataset import digest
from mac_training_baselines import (
    conditions,
    fit_transform_state,
    group_weights,
    label_interval,
    load_embeddings,
    pool,
    read_table,
    transform,
)
from scipy.optimize import minimize
from train_integrity_endpoints import (
    BASELINES,
    load_data,
)
from train_integrity_endpoints import (
    fit_model as fit_baseline,
)
from train_integrity_endpoints import (
    predict_model as predict_baseline,
)
from verify_dataset import require

TASK = "enzyme_residual_activity_after_alkali"
PROTOCOL = "joint_strict"
TARGET = 20.0

# These values are explicit in the frozen protocol narratives for these studies.
# The study key is used to look up source evidence, never as a model covariate.
REVIEWED_RETEST = {
    "10.1046/j.1432-1033.2002.03153.x": (10.0, 30.0, None),
    "10.1186/s12896-016-0310-9": (None, 55.0, 1 / 6),
    "10.1093/protein/1.4.319": (None, 25.0, None),
    "10.1128/AEM.71.6.3285-3293.2005": (8.0, 25.0, None),
    "10.1128/AEM.67.4.1744-1750.2001": (10.0, 50.0, None),
}


@dataclass(frozen=True)
class Recipe:
    blocks: tuple[str, ...]
    alpha: float = 0.05
    huber: float = 10.0
    kernel: float = 0.0
    response: str = "native"
    support_shrink: float = 0.0
    reference_weight: float = 0.0
    reference_prior: bool = False

    @property
    def name(self):
        fields = ["+".join(self.blocks), f"a={self.alpha:g}", f"h={self.huber:g}"]
        if self.kernel:
            fields.append(f"rbf={self.kernel:g}")
        if self.response != "native":
            fields.append(self.response)
        if self.support_shrink:
            fields.append(f"shrink={self.support_shrink:g}")
        if self.reference_weight:
            fields.append(f"reference={self.reference_weight:g}")
        if self.reference_prior:
            fields.append("reference_prior")
        return "|".join(fields)


ROUND_RECIPES = {
    1: tuple(
        Recipe(("condition",), alpha=alpha, huber=huber)
        for alpha in (0.015, 0.05, 0.2, 0.6)
        for huber in (5.0, 10.0, 25.0)
    ),
    2: tuple(
        Recipe((feature,), alpha=alpha, huber=huber)
        for feature in ("exposure", "reviewed_retest")
        for alpha in (0.03, 0.15, 0.45)
        for huber in (10.0, 25.0)
    ),
    3: tuple(
        Recipe((feature,), alpha=alpha, kernel=kernel)
        for feature in ("reviewed_retest", "exposure_interactions")
        for alpha in (0.03, 0.15)
        for kernel in (0.0, 0.8, 1.6)
    ),
    4: tuple(
        Recipe((feature, sequence), alpha=alpha, kernel=kernel)
        for feature in ("condition", "exposure_interactions")
        for sequence in ("physchem", "esm35", "esm150")
        for alpha in (0.04, 0.2)
        for kernel in (0.0, 1.4)
    ),
    5: tuple(
        Recipe(blocks, alpha=0.05, response=response, support_shrink=shrink)
        for blocks in (("reviewed_retest",), ("exposure_interactions",), ("condition", "esm35"))
        for response in ("native", "asinh")
        for shrink in (0.0, 0.8, 1.6)
        if response != "native" or shrink
    ),
    6: tuple(
        Recipe(blocks, alpha=alpha, reference_weight=weight)
        for blocks in (
            ("reviewed_retest",),
            ("exposure_interactions",),
            ("condition", "physchem"),
            ("condition", "esm35"),
        )
        for alpha in (0.05, 0.2)
        for weight in (0.12, 0.28)
    ),
    7: tuple(
        Recipe(blocks, alpha=alpha, reference_weight=weight, reference_prior=True)
        for blocks in (
            ("reviewed_retest",),
            ("exposure_interactions",),
            ("condition", "physchem"),
            ("condition", "esm35"),
        )
        for alpha in (0.05, 0.2)
        for weight in (0.3, 0.65)
    ),
}
ROUND_NAMES = {
    1: "interval_loss_and_penalty",
    2: "audited_retest_and_exposure",
    3: "exposure_interactions_and_kernel",
    4: "sequence_composition_and_embeddings",
    5: "response_transform_and_support_shrinkage",
    6: "downweighted_reference_data",
    7: "reference_prior_then_direct_assay_fit",
    8: "incumbent_anchored_ensemble_with_inner_consistency_gate",
}
INCUMBENT = Recipe(("condition", "esm35"))


def number(value):
    return float(value) if value is not None and value != "" else np.nan


def assay_values(row):
    p = json.loads(row.get("readout_protocol_json") or "{}")
    study = row.get("study_id")
    audited = REVIEWED_RETEST.get(study, (None, None, None))
    if study == "10.1186/s12896-016-0310-9":
        hit = re.search(r"own optimal pH\s+(\d+(?:\.\d+)?)", p.get("protocol", ""))
        if hit:
            audited = (float(hit[1]), *audited[1:])
    aliases = (
        ("assay_ph", "retest_ph", "ph"),
        ("assay_temperature_c", "retest_temperature_c", "temperature_c"),
        ("assay_duration_h", "retest_duration_h"),
    )
    return [
        number(next((p[k] for k in names if p.get(k) not in (None, "")), fallback))
        for names, fallback in zip(aliases, audited, strict=True)
    ]


def exposure(row):
    return np.array(
        [
            number(row.get(field))
            for field in (
                "exposure_ph",
                "exposure_temperature_c",
                "exposure_duration_h",
            )
        ]
    )


def condition_block(row, block):
    p, t, duration = exposure(row)
    logtime = np.log1p(duration)
    base = [p, t, logtime]
    if block == "exposure":
        return base
    assay_p, assay_t, assay_h = assay_values(row)
    retest = [*base, assay_p, assay_t, np.log1p(assay_h), p - assay_p, t - assay_t]
    if block == "reviewed_retest":
        return retest
    return [
        *retest,
        (p - 10) * logtime,
        (t - 30) * logtime,
        (p - 10) * (t - 30),
        *(max(p - knot, 0) for knot in (9, 10.5, 12)),
    ]


def block_data(rows, block, features):
    if block == "condition":
        values, categories = zip(*(conditions(row) for row in rows), strict=True)
        return np.array(values), categories
    if block in {"exposure", "reviewed_retest", "exposure_interactions"}:
        return np.array([condition_block(row, block) for row in rows]), None
    return np.array([features[block][row["construct_id"]] for row in rows]), None


def build_matrix(rows, recipe, features, state=None):
    states, matrices = {}, []
    for block in recipe.blocks:
        values, categories = block_data(rows, block, features)
        fit = fit_transform_state(values, categories) if state is None else state[block]
        matrices.append(transform(values, categories, fit))
        states[block] = fit
    return np.column_stack(matrices), states


def gaussian(left, right, width):
    squares = (left**2).sum(axis=1)[:, None] + (right**2).sum(axis=1)[None, :] - 2 * left @ right.T
    return np.exp(-np.maximum(squares, 0.0) / (2 * width**2))


def endpoint_scale(values, kind):
    if kind == "asinh":
        return np.arcsinh(values / 25) * 25
    return values


def invert_scale(values, kind):
    if kind == "asinh":
        return np.sinh(values / 25) * 25
    return values


def anchors(bounds):
    lower, upper = bounds.T
    finite = np.isfinite(lower) & np.isfinite(upper)
    result = np.where(np.isfinite(lower), lower, upper)
    result[finite] = (lower[finite] + upper[finite]) * 0.5
    return result


def solve(matrix, bounds, weights, recipe, offset=None):
    transformed = endpoint_scale(bounds, recipe.response)
    if offset is not None:
        transformed -= offset[:, None]
    center = float(weights @ anchors(transformed))
    bounds = (transformed - center) / 10
    x = np.column_stack((np.ones(len(matrix)), matrix))
    cutoff = recipe.huber / 10

    def objective(coef):
        residual = x @ coef
        residual -= np.clip(residual, bounds[:, 0], bounds[:, 1])
        magnitude = np.abs(residual)
        loss = np.where(magnitude <= cutoff, 0.5 * residual**2, cutoff * (magnitude - 0.5 * cutoff))
        penalty = np.r_[0.0, coef[1:]] * recipe.alpha
        return (
            float(weights @ loss + 0.5 * coef @ penalty),
            x.T @ (weights * np.clip(residual, -cutoff, cutoff)) + penalty,
        )

    fitted = minimize(
        objective,
        np.zeros(x.shape[1]),
        jac=True,
        method="L-BFGS-B",
        options={"maxiter": 1200, "ftol": 1e-12, "gtol": 1e-8},
    )
    require(
        fitted.success and np.isfinite(fitted.x).all(),
        f"{recipe.name}: optimization did not converge: {fitted.message}",
    )
    return fitted.x, center


def model_value(matrix, model, recipe):
    if recipe.kernel:
        matrix = gaussian(matrix, model["kernel_train"], recipe.kernel) @ model["projection"]
    coef = model["coef"]
    return model["center"] + 10 * (matrix @ coef[1:] + coef[0])


def fit_core(rows, recipe, features, weights, offset=None):
    x, state = build_matrix(rows, recipe, features)
    model = {"state": state}
    if recipe.kernel:
        kernel = gaussian(x, x, recipe.kernel)
        values, vectors = np.linalg.eigh((kernel + kernel.T) * 0.5)
        keep = values > 1e-8
        roots = np.sqrt(values[keep])
        model.update(kernel_train=x, projection=vectors[:, keep] / roots)
        x = vectors[:, keep] * roots
    model["coef"], model["center"] = solve(
        x, np.array([label_interval(r) for r in rows]), weights, recipe, offset
    )
    return model


def fit_model(rows, recipe, features, references):
    ref_weights = group_weights(references) if references else np.array([])
    a_weights = group_weights(rows)
    if recipe.reference_prior and references:
        prior = fit_core(references, recipe, features, ref_weights)
        x, _ = build_matrix(rows, recipe, features, prior["state"])
        signal = model_value(x, prior, recipe)
        prior_center = float(a_weights @ signal)
        offset = recipe.reference_weight * np.clip(signal - prior_center, -25, 25)
        model = fit_core(rows, recipe, features, a_weights, offset)
        model["prior"] = prior
        model["prior_center"] = prior_center
    elif recipe.reference_weight and references and not recipe.reference_prior:
        weights = np.r_[
            a_weights * (1 - recipe.reference_weight), ref_weights * recipe.reference_weight
        ]
        model = fit_core(rows + references, recipe, features, weights)
    else:
        model = fit_core(rows, recipe, features, a_weights)
    model["exposure"] = np.array([exposure(r) for r in rows])
    model["exposure_prior"] = float(
        a_weights @ anchors(np.array([label_interval(r) for r in rows]))
    )
    return model


def run_model(held, model, recipe, features):
    x, _ = build_matrix(held, recipe, features, model["state"])
    signal = model_value(x, model, recipe)
    if "prior" in model:
        xp, _ = build_matrix(held, recipe, features, model["prior"]["state"])
        contribution = model_value(xp, model["prior"], recipe) - model["prior_center"]
        signal += recipe.reference_weight * np.clip(contribution, -25, 25)
    output = invert_scale(signal, recipe.response)
    if recipe.support_shrink:
        raw = np.array([exposure(r) for r in held])
        raw[:, 2] = np.log1p(raw[:, 2])
        train = model["exposure"].copy()
        train[:, 2] = np.log1p(train[:, 2])
        delta = (raw[:, None, :] - train[None, :, :]) / np.array([1.0, 10.0, 1.0])
        distance = np.sqrt((delta**2).sum(axis=2)).min(axis=1)
        strength = np.exp(-recipe.support_shrink * np.maximum(distance - 0.75, 0) ** 2)
        output = strength * output + (1 - strength) * model["exposure_prior"]
    return np.maximum(output, 0)


def error_for(rows, prediction):
    bounds = np.array([label_interval(row) for row in rows])
    prediction = np.asarray(prediction, dtype=float)
    return np.abs(prediction - np.clip(prediction, bounds[:, 0], bounds[:, 1]))


def macro(rows, predicted):
    grouped = defaultdict(list)
    for row, error in zip(rows, error_for(rows, predicted), strict=True):
        grouped[row["study_id"]].append(error)
    return float(np.mean([np.mean(errors) for errors in grouped.values()]))


def partition(observations, folds):
    rows = {key: r for key, r in observations.items() if r["task_id"] == TASK}
    real_folds, groups, covered = [], {}, []
    for (protocol, fold), entries in sorted(folds.items()):
        if protocol != PROTOCOL:
            continue
        parts = {"train": [], "test": []}
        for entry in entries:
            oid = entry["observation_id"]
            if oid in rows:
                g = entry["group_id"]
                require(groups.setdefault(oid, g) == g and g, f"Changed group for {oid}")
                parts[entry["assignment"]].append(rows[oid])
        train, held = parts["train"], parts["test"]
        if held:
            require(train, f"No training observations for {fold}")
            require(
                not {r["construct_id"] for r in train} & {r["construct_id"] for r in held},
                f"Construct crosses {fold}",
            )
            require(
                not {groups[r["observation_id"]] for r in train}
                & {groups[r["observation_id"]] for r in held},
                f"Group crosses {fold}",
            )
            covered.extend(r["observation_id"] for r in held)
            real_folds.append((fold, train, held))
    require(
        Counter(covered) == Counter(list(rows)), "Outer folds must cover each assay exactly once"
    )
    require(len(rows) == 62 and len(real_folds) == 5, "Frozen primary comparison cohort changed")
    return rows, real_folds, groups


def nested_groups(rows, by_id):
    groups = defaultdict(list)
    for row in rows:
        groups[by_id[row["observation_id"]]].append(row)
    for key, held in sorted(groups.items()):
        train = [row for other, members in groups.items() if other != key for row in members]
        require(train and held, "Missing nested training or evaluation rows")
        yield train, held


def write_report(output, rows, folds, groups, features, limit, reference):
    predictions = defaultdict(dict)
    selections = defaultdict(dict)
    reference_use = defaultdict(dict)
    fixed = {"condition_baseline": BASELINES[1], "esm35_baseline": BASELINES[3]}
    for fold, train, held in folds:
        outer_reference = without_related_references(reference, held)
        for name, recipe in fixed.items():
            values = predict_baseline(held, fit_baseline(train, recipe, features), features)
            predictions[name].update(
                (r["observation_id"], float(v)) for r, v in zip(held, values, strict=True)
            )
        scored = []
        for round_id in range(1, min(limit, 7) + 1):
            recipes = ROUND_RECIPES[round_id]
            if round_id >= 6 and not reference["rows"]:
                continue
            current = score_recipes(recipes, train, groups, features, outer_reference)
            scored.extend(current)
            results = sorted(
                current if round_id >= 6 else scored,
                key=lambda result: (result["inner_mae"], result["recipe"].name),
            )
            best = results[0]
            name = f"round_{round_id}"
            fit_outer(
                name,
                best,
                train,
                held,
                features,
                outer_reference,
                predictions,
                selections,
                reference_use,
                fold,
            )
        if limit == 8:
            incumbent = score_recipes((INCUMBENT,), train, groups, features, outer_reference)[0]
            selected = select_stable_alternatives(scored, incumbent)
            base = np.array([predictions["esm35_baseline"][r["observation_id"]] for r in held])
            alternatives = []
            for candidate in selected:
                recipe = candidate["recipe"]
                refs = select_references(outer_reference, held, recipe, train)
                alternatives.append(
                    run_model(held, fit_model(train, recipe, features, refs), recipe, features)
                )
            combined = 0.65 * base + 0.35 * np.mean(alternatives, axis=0) if alternatives else base
            selections["round_8"][fold] = {
                "incumbent": encode_candidate(incumbent),
                "alternative_weight": 0.35 if alternatives else 0.0,
                "alternatives": [encode_candidate(candidate) for candidate in selected],
            }
            predictions["round_8"].update(
                (row["observation_id"], float(value))
                for row, value in zip(held, combined, strict=True)
            )
    results = summarize_outputs(rows, groups, predictions)
    rule = {
        "target_interval_mae_pp": TARGET,
        "criterion": "strictly_below",
        "test_population": "frozen joint-strict development groups, previously examined",
    }
    report = {
        "scope": rule,
        "requested_round_limit": limit,
        "executed_rounds": [int(k.split("_")[-1]) for k in predictions if k.startswith("round_")],
        "reference_training_available": bool(reference["rows"]),
        "results": results,
        "fold_selection": selections,
        "fold_reference_rows": reference_use,
        "round_definitions": ROUND_NAMES,
        "selection_rule": (
            "Lowest inner-study macro interval MAE. Round eight also requires a consistent "
            "improvement over the incumbent. Outer labels are used only to score predictions."
        ),
    }
    output.mkdir(parents=True, exist_ok=True)
    write_predictions(output / "heldout_predictions.csv", rows, groups, predictions)
    return report


def without_related_references(reference, held):
    blocked = set().union(
        *(reference["excluded"].get(row["observation_id"], set()) for row in held)
    )
    return {
        **reference,
        "rows": [row for row in reference["rows"] if row["observation_id"] not in blocked],
    }


def select_references(reference, held, recipe, training):
    if not recipe.reference_weight:
        return []
    rows = without_related_references(reference, held)["rows"]
    if not recipe.reference_prior or not rows:
        return rows
    a = np.array([exposure(row) for row in training])
    b = np.array([exposure(row) for row in rows])
    a[:, 2] = np.log1p(a[:, 2])
    b[:, 2] = np.log1p(b[:, 2])
    scaled = (b[:, None, :] - a[None, :, :]) / np.array([1.0, 10.0, 1.0])
    distance = np.sqrt((scaled**2).sum(axis=2)).min(axis=1)
    return [row for row, separation in zip(rows, distance, strict=True) if separation <= 2.5]


def score_recipes(recipes, rows, groups, features, reference):
    by_recipe = {recipe: [] for recipe in recipes}
    for train, held in nested_groups(rows, groups):
        for recipe in recipes:
            if recipe == INCUMBENT:
                baseline = BASELINES[3]
                predicted = predict_baseline(
                    held, fit_baseline(train, baseline, features), features
                )
            else:
                refs = select_references(reference, held, recipe, train)
                fitted = fit_model(train, recipe, features, refs)
                predicted = run_model(held, fitted, recipe, features)
            by_recipe[recipe].append(macro(held, predicted))
    return [
        {"recipe": recipe, "inner_mae": float(np.mean(errors)), "inner_group_maes": errors}
        for recipe, errors in by_recipe.items()
    ]


def select_stable_alternatives(scored, incumbent):
    candidates = [
        result
        for result in scored
        if result["inner_mae"] < incumbent["inner_mae"] - 1
        and np.mean(np.array(result["inner_group_maes"]) < incumbent["inner_group_maes"]) >= 0.75
    ]
    return sorted(candidates, key=lambda result: (result["inner_mae"], result["recipe"].name))[:2]


def encode_candidate(candidate):
    recipe = candidate["recipe"]
    return {
        "name": recipe.name,
        "config": asdict(recipe),
        "inner_mae": candidate["inner_mae"],
        "inner_group_maes": candidate["inner_group_maes"],
    }


def fit_outer(name, best, train, held, features, reference, predictions, selections, used, fold):
    recipe = best["recipe"]
    refs = select_references(reference, held, recipe, train)
    values = run_model(held, fit_model(train, recipe, features, refs), recipe, features)
    selections[name][fold] = encode_candidate(best)
    used[name][fold] = len(refs)
    predictions[name].update(
        (row["observation_id"], float(value)) for row, value in zip(held, values, strict=True)
    )


def summarize_outputs(rows, groups, predictions):
    results = {}
    baseline = predictions["esm35_baseline"]
    for name, values in predictions.items():
        require(values.keys() == rows.keys(), f"Incomplete prediction coverage for {name}")
        members = list(rows.values())
        preds = [values[k] for k in rows]
        scores = defaultdict(list)
        point_errors = []
        for key, row in rows.items():
            error = float(error_for([row], [values[key]])[0])
            scores[groups[key]].append(error - float(error_for([row], [baseline[key]])[0]))
            if row["label_kind"] == "point":
                point_errors.append(error)
        delta = np.array([np.mean(group) for _, group in sorted(scores.items())])
        rng = np.random.default_rng(20261209)
        interval = np.percentile(rng.choice(delta, (5000, len(delta))).mean(axis=1), (2.5, 97.5))
        main = macro(members, preds)
        results[name] = {
            "study_macro_interval_mae_pp": main,
            "point_only_mae_pp": float(np.mean(point_errors)),
            "target_met_on_historical_development": main < TARGET,
            "paired_group_macro_delta_vs_esm35_pp": float(delta.mean()),
            "paired_group_bootstrap_95_pp": interval.tolist(),
            "evaluation_rows": len(rows),
            "independent_groups": len(scores),
        }
    return results


def write_predictions(path, rows, groups, predictions):
    fields = (
        "model",
        "observation_id",
        "construct_id",
        "study_id",
        "group_id",
        "pH",
        "hours",
        "temperature_c",
        "lower",
        "upper",
        "prediction",
        "interval_error_pp",
    )
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, lineterminator="\n")
        writer.writerow(fields)
        for name, values in predictions.items():
            for key, r in sorted(rows.items()):
                p, temp, hours = exposure(r)
                writer.writerow(
                    (
                        name,
                        key,
                        r["construct_id"],
                        r["study_id"],
                        groups[key],
                        p,
                        hours,
                        temp,
                        *label_interval(r),
                        values[key],
                        float(error_for([r], [values[key]])[0]),
                    )
                )


def load_references(directory, cache_path, views, strict_ids, features):
    if directory is None:
        return {"rows": [], "excluded": {}, "manifest_sha256": None}
    manifest_path = directory / "manifest.json"
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    require(
        manifest["views_manifest_sha256"] == digest(views / "views_manifest.json"),
        "Reference exclusion table does not match frozen views",
    )
    rows = read_table(directory, "training_observations.csv", manifest)
    keys = {row["observation_id"] for row in rows}
    require(len(keys) == len(rows) and not keys & strict_ids, "Invalid auxiliary observation IDs")
    for row in rows:
        require(
            row["task_id"] == TASK
            and row["unit"] == "percent"
            and row["denominator"] == "same_construct_untreated"
            and row["model_eligible"] == "false"
            and row["sequence_status"] == "reference_only"
            and row["evidence_role"] in {"candidate", "auxiliary"}
            and np.isfinite(exposure(row)).all(),
            "Reference row has incompatible semantics",
        )
        if row["study_id"] == "10.3390/foods12040879":
            # The normalized exposure key omits the two explicitly named source buffers.
            locator = row["source_locator"].casefold()
            settings = json.loads(row["exposure_metadata_json"] or "{}")
            if "caps" in locator:
                settings["buffer"] = "CAPS"
            elif "phosphate" in locator:
                settings["buffer"] = "phosphate–NaOH"
            elif "gly_naoh" in locator:
                settings["buffer"] = "glycine–NaOH"
            row["exposure_metadata_json"] = json.dumps(settings, ensure_ascii=False)
    excluded = defaultdict(set)
    for link in read_table(directory, "excluded_pairs.csv", manifest):
        a, b = link["strict_observation_id"], link["reference_observation_id"]
        require(
            a in strict_ids and b in keys, "Reference link is outside its registered populations"
        )
        excluded[a].add(b)
    descriptor_path = directory / "reference_physchem.json"
    require(
        digest(descriptor_path) == manifest["reference_physchem_sha256"],
        "Reference physicochemical descriptor hash differs",
    )
    descriptors = json.loads(descriptor_path.read_text(encoding="utf-8"))
    b_constructs = {row["construct_id"] for row in rows}
    require(b_constructs == descriptors.keys(), "Reference chain and descriptor populations differ")
    require(
        not b_constructs & features["physchem"].keys(), "Reference and assay construct IDs overlap"
    )
    embedding, _ = load_embeddings([f"M3_35M={cache_path}"])
    chains = defaultdict(list)
    for row in read_table(directory, "reference_chains.csv", manifest):
        require(row["construct_id"] in b_constructs, "Unknown reference construct")
        chains[row["construct_id"]].append(row)
    for cid, desc in descriptors.items():
        features["physchem"][cid] = np.array(desc)
        vectors = pool(cid, chains[cid], embedding, "M3_35M")
        require(vectors is not None, f"No reference 35M descriptor for {cid}")
        features["esm35"][cid] = np.concatenate(vectors)
    return {
        "rows": rows,
        "excluded": excluded,
        "manifest_sha256": digest(manifest_path),
        "embedding_sha256": digest(cache_path),
    }


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--views", type=Path, required=True)
    p.add_argument("--auxiliary", type=Path, required=True)
    p.add_argument("--embedding", action="append", required=True)
    p.add_argument("--output", type=Path, required=True)
    p.add_argument("--reference-directory", type=Path)
    p.add_argument("--reference-embedding", type=Path)
    p.add_argument("--max-round", type=int, choices=range(1, 9), default=8)
    a = p.parse_args()
    if a.max_round >= 6 and (a.reference_directory is None or a.reference_embedding is None):
        p.error("Rounds 6–8 require the checked reference sidecar and its 35M cache")
    observations, blocks, splits, _ = load_data(a.views, a.embedding, a.auxiliary)
    rows, folds, groups = partition(observations, splits)
    reference = load_references(
        a.reference_directory, a.reference_embedding, a.views, set(rows), blocks
    )
    report = write_report(a.output, rows, folds, groups, blocks, a.max_round, reference)
    report["reference_manifest_sha256"] = reference["manifest_sha256"]
    report["reference_embedding_sha256"] = reference.get("embedding_sha256")
    report["frozen_views_sha256"] = digest(a.views / "views_manifest.json")
    report["code_sha256"] = digest(Path(__file__))
    report["prediction_sha256"] = digest(a.output / "heldout_predictions.csv")
    (a.output / "report.json").write_text(
        json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8"
    )
    print(json.dumps(report["results"], indent=2))


if __name__ == "__main__":
    main()
