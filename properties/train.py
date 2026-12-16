"""Group-held-out multivariate regression with interval and pairwise losses."""

import json
from collections import defaultdict
from itertools import combinations
from statistics import mean

import duckdb
import numpy as np

from . import VERSION
from .database import Assay, Features, digest, validate_groups

AA = "ACDEFGHIKLMNPQRSTVWY"
MODES = ("condition", "composition", "interaction", "joint", "md", "joint_md")
AUX = (("chemical_pct", "chemical_assay"), ("monomer_pct", "physical_assay"))


def vector(row: Features, mode):
    ph = (row.ph - 7) / 7
    temp = row.temperature_c / 100
    duration = np.log1p(row.duration_h)
    pressure = np.log1p(row.pressure_mpa or 0)
    env = [ph, ph**2, temp, temp**2, duration, pressure, float(row.pressure_mpa is None), ph * temp]
    if mode == "condition":
        return env
    s = row.sequence
    seq = [np.log(len(s)), *(s.count(a) / len(s) for a in AA)]
    if mode == "composition":
        return env + seq
    features = env + seq + np.outer([ph, temp, duration, pressure], seq).ravel().tolist()
    if mode.endswith("md"):
        if row.md_contact_fraction is None:
            raise ValueError("Missing MD data; compare on a fully matched subset")
        features.append(row.md_contact_fraction)
    return features


def spans(row):
    return (
        row.lower if row.lower is not None else -np.inf,
        row.upper if row.upper is not None else np.inf,
    )


def pairs(rows):
    blocks = defaultdict(dict)
    for i, r in enumerate(rows):
        if not r.batch_id:
            continue
        key = (
            r.study_id,
            r.task_id,
            r.unit,
            r.denominator,
            r.parent_id,
            r.batch_id,
            r.exposure_id,
            r.readout_id,
        )
        if r.sequence in blocks[key]:
            raise ValueError("Aggregate technical replicates before pairing")
        blocks[key][r.sequence] = i
    for block in blocks.values():
        for i, j in combinations(block.values(), 2):
            a, b = spans(rows[i]), spans(rows[j])
            low, high = a[0] - b[1], a[1] - b[0]
            if low > 0:
                yield i, j, low, high
            elif high < 0:
                yield j, i, -high, -low


def fit(rows, mode, rank_weight, feature_limit=3.0):
    x = np.asarray([vector(r, mode) for r in rows])
    center = x.mean(0)
    scale = x.std(0)
    scale[scale < 1e-8] = 1
    x = (x - center) / scale
    if feature_limit:
        x = np.clip(x, -feature_limit, feature_limit)
    targets = ["primary"]
    bounds = [[spans(r) for r in rows]]
    if mode.startswith("joint"):
        for name, _ in AUX:
            values = [getattr(r, name) for r in rows]
            if all(v is None for v in values):
                continue
            targets.append(name)
            bounds.append([(v, v) if v is not None else (-np.inf, np.inf) for v in values])
        if len(targets) == 1:
            raise ValueError("No linked analytical supervision in training fold")
    low, high = np.array(bounds).T
    mid = np.where(np.isfinite(low), low, high)
    mid = np.where(np.isfinite(high), mid / 2 + high / 2, mid)
    mid[~np.isfinite(mid)] = np.nan
    mu = np.nanmean(mid, axis=0)
    sd = np.nanstd(mid, axis=0)
    sd[sd < 1e-8] = 1
    low, high = (low - mu) / sd, (high - mu) / sd
    # Never impute an unmeasured target. A missing cell has zero interval loss.
    design = np.column_stack([np.ones(len(rows)), x])
    diffs = np.array([design[i] - design[j] for i, j, _, _ in pairs(rows)])
    counts = np.isfinite(mid).sum(0)
    step = 1 / (
        1
        + np.sum(design**2) / min(counts)
        + (0.25 * rank_weight * np.mean(np.sum(diffs**2, axis=1)) if len(diffs) else 0)
    )
    weights = np.zeros((design.shape[1], len(targets)))
    for _ in range(800):
        y = design @ weights
        grad = design.T @ (y - np.clip(y, low, high)) / counts
        if len(diffs) and rank_weight:
            z = np.clip(diffs @ weights[:, 0], -40, 40)
            grad[:, 0] -= rank_weight * (diffs.T @ (1 / (1 + np.exp(z)))) / len(diffs)
        grad[1:] += 0.1 * weights[1:]
        update = weights - step * grad
        # Trace-norm shrinkage couples task coefficients without using assay values at inference.
        u, s, v = np.linalg.svd(update[1:], full_matrices=False)
        update[1:] = (u * np.maximum(s - step * 0.05, 0)) @ v
        if np.max(abs(update - weights)) < 1e-8:
            weights = update
            break
        weights = update
    return dict(
        version=VERSION,
        mode=mode,
        targets=targets,
        feature_limit=feature_limit,
        center=center.tolist(),
        scale=scale.tolist(),
        mu=mu.tolist(),
        sd=sd.tolist(),
        weights=weights.tolist(),
    )


def predict(model, row):
    if model["version"] != VERSION:
        raise ValueError("Unknown model format")
    x = (np.array(vector(row, model["mode"])) - model["center"]) / model["scale"]
    if model["feature_limit"]:
        x = np.clip(x, -model["feature_limit"], model["feature_limit"])
    y = (np.r_[1.0, x] @ model["weights"]) * model["sd"] + model["mu"]
    return dict(zip(model["targets"], y.tolist(), strict=True))


def metrics(rows, pred):
    error, ranking, gap = defaultdict(list), defaultdict(list), defaultdict(list)
    for row, value in zip(rows, pred, strict=True):
        lo, hi = spans(row)
        error[row.study_id].append(max(lo - value, 0.0, value - hi))
    for i, j, lo, hi in pairs(rows):
        diff = pred[i] - pred[j]
        study = rows[i].study_id
        ranking[study].append(0.5 if abs(diff) < 1e-9 else float(diff > 0))
        gap[study].append(max(lo - diff, 0.0, diff - hi))

    def macro(values):
        return mean(mean(v) for v in values.values()) if values else None

    return dict(
        interval_mae=macro(error),
        order_agreement=macro(ranking),
        gap_interval_mae=macro(gap),
        ordered_pairs=sum(map(len, ranking.values())),
        studies_with_pairs=len(ranking),
    )


def train(
    database,
    out,
    task,
    mode,
    rank_weight=0.1,
    matched_md=False,
    auxiliary="both",
    feature_limit=3.0,
):
    if feature_limit < 0 or not np.isfinite(feature_limit):
        raise ValueError("Invalid feature limit")
    if mode not in MODES or not np.isfinite(rank_weight) or rank_weight < 0:
        raise ValueError("Invalid model options")
    with duckdb.connect(str(database), read_only=True) as db:
        cursor = db.execute("SELECT * FROM assays WHERE task_id=? ORDER BY observation_id", [task])
        keys = [col[0] for col in cursor.description]
        rows = [Assay(**dict(zip(keys, r, strict=True))) for r in cursor.fetchall()]
    if auxiliary != "both":
        if not mode.startswith("joint") or auxiliary not in ("chemical", "physical"):
            raise ValueError("Select auxiliary labels only for joint models")
        exclude = AUX[1] if auxiliary == "chemical" else AUX[0]
        rows = [r.model_copy(update=dict.fromkeys(exclude)) for r in rows]
    if matched_md:
        rows = [r for r in rows if r.md_contact_fraction is not None]
    validate_groups(rows)
    groups = sorted({r.group_id for r in rows})
    if len(groups) < 2:
        raise ValueError("At least two independent groups required for evaluation")
    if len({(r.unit, r.denominator) for r in rows}) != 1:
        raise ValueError("Incompatible endpoint scales")
    if mode.startswith("joint"):
        for _, field in AUX:
            ids = {getattr(r, field) for r in rows} - {None}
            if len(ids) > 1:
                raise ValueError(f"Incompatible {field} definitions")
    predictions = {}
    folds = []
    for held in groups:
        training = [r for r in rows if r.group_id != held]
        testing = [r for r in rows if r.group_id == held]
        model = fit(training, mode, rank_weight, feature_limit)
        folds.append(
            dict(group_id=held, train=len(training), test=len(testing), targets=model["targets"])
        )
        for row in testing:
            predictions[row.observation_id] = predict(model, row)["primary"]
    result = metrics(rows, [predictions[r.observation_id] for r in rows])
    info = dict(
        task_id=task,
        unit=rows[0].unit,
        denominator=rows[0].denominator,
        mode=mode,
        rank_weight=rank_weight,
        feature_limit=feature_limit,
        matched_md=matched_md,
        auxiliary=auxiliary if mode.startswith("joint") else None,
        training_range={
            k: [min(vals), max(vals)]
            if (vals := [getattr(r, k) for r in rows if getattr(r, k) is not None])
            else None
            for k in ("ph", "temperature_c", "duration_h", "pressure_mpa")
        },
        rows=len(rows),
        groups=len(groups),
        database_sha256=digest(database),
        version=VERSION,
    )
    report = dict(**info, folds=folds, metrics=result)
    final = {**fit(rows, mode, rank_weight, feature_limit), **info}
    out.mkdir(exist_ok=True, parents=True)
    for filename, data in [("report", report), ("heldout", predictions), ("model", final)]:
        (out / f"{filename}.json").write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")
    return report
