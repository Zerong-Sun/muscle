"""Sensitivity checks for the frozen v0.5 development run. No external test outcomes."""

import json
from collections import defaultdict
from pathlib import Path
from statistics import mean, median
from tempfile import TemporaryDirectory

import duckdb
import numpy as np

from properties import multienvironment as bench
from properties.database import Assay, digest
from properties.train import fit, pairs, predict

DATABASE = bench.ROOT / "v5/local/properties.duckdb"
PREVIOUS = Path(__file__).resolve().parents[1] / "2026-12-17"
FLAGGED = {"1737020", "1993203"}
MODES = ("zero", "rule", "linear", "spline", "window")


def thermal_check(db, rows):
    if not rows or any(r["split"] != "train" or r["status"] != "development" for r in rows):
        raise ValueError("Only the development subset may be analyzed")
    ids = sorted({i for r in rows for (i,) in r["rows"]})
    y = np.array([r["D"] for r in rows])
    # Recompute from the locked upstream training file, separately from DuckDB labels.
    path = bench.ROOT / "v4/raw/data/subsets/mutation_tm/train.parquet"
    if digest(path) != bench.SOURCES["raw/data/subsets/mutation_tm/train.parquet"]:
        raise ValueError("Unexpected Tm source")
    obs = db.execute(
        """select file_row_number, tm, dtm, pmid, ph
        from read_parquet(?, file_row_number=true) where file_row_number in (select unnest(?))
        order by file_row_number""",
        [str(path), ids],
    ).fetchall()
    data = {i: (tm, dtm) for i, tm, dtm, _, _ in obs}
    coeff = np.zeros((len(rows), len(ids)))
    agreement = []
    for k, r in enumerate(rows):
        ix = [i for (i,) in r["rows"]]
        signs = [-1, 1, 1, -1]
        coeff[k, [ids.index(i) for i in ix]] = signs
        dtm = [data[i][1] for i in ix]
        if None not in dtm:
            agreement.append(abs(y[k] - np.dot(signs, dtm)))
    np.testing.assert_allclose(coeff @ [data[i][0] for i in ids], y, atol=1e-8, rtol=0)
    flags = {}
    for paper in sorted(FLAGGED):
        reads = [(ph, tm) for _, tm, _, pmid, ph in obs if pmid == paper]
        flags[paper] = dict(
            source_rows=len(reads),
            comparisons=sum(r["pmid"] == paper for r in rows),
            tm_by_ph={str(p): sorted({t for ph, t in reads if ph == p}) for p, _ in sorted(reads)},
        )
    comparison = {}
    for label, sample in [
        ("original", rows),
        ("excluding_two_sources", [r for r in rows if r["pmid"] not in FLAGGED]),
    ]:
        groups = np.array([r["group"] for r in sample])
        target = np.array([r["D"] for r in sample])
        keep = np.zeros(len(sample), dtype=bool)
        preds = {}
        for mode in MODES:
            x = np.stack(
                [bench.features(r["ma"], r["mb"], r["low"], r["high"], mode) for r in sample]
            )
            if mode == "zero":
                x *= 0
            if mode == "window":
                x = np.column_stack((x, bench.windows(db, sample)))
            p = np.zeros(len(sample))
            for g in sorted(set(groups)):
                train = groups != g
                training = [r for r in sample if r["group"] != g]
                lo, hi = min(r["low"] for r in training), max(r["high"] for r in training)
                keep[~train] = [lo <= r["low"] < r["high"] <= hi for r in sample if r["group"] == g]
                p[~train] = x[~train] @ bench.train_d(training, x[train], target[train])
            if label == "original":
                np.testing.assert_allclose(p, [r[mode][0] for r in sample], atol=1e-8, rtol=0)
            preds[mode] = abs(target - p)
        comparison[label] = {}
        for name, mask in [("all", np.ones(len(sample), bool)), ("in_fold_range", keep)]:
            subset = [r for r, use in zip(sample, mask, strict=True) if use]
            group_errors = {k: bench.reduce_groups(subset, e[mask]) for k, e in preds.items()}
            diff = [e - group_errors["zero"][g] for g, e in group_errors["rule"].items()]
            comparison[label][name] = dict(
                comparisons=len(subset),
                groups=len(diff),
                mae_C={k: mean(v.values()) for k, v in group_errors.items()},
                rule_better_tied_worse=[
                    sum(d < -1e-8 for d in diff),
                    sum(abs(d) <= 1e-8 for d in diff),
                    sum(d > 1e-8 for d in diff),
                ],
            )
    return dict(
        source_rows=len(ids),
        variants=len({v for r in rows for v in (r["a"], r["b"])}),
        papers=len({r["pmid"] for r in rows}),
        contrast_rank=int(np.linalg.matrix_rank(coeff)),
        matching_dtm_available=len(agreement),
        max_dtm_difference_C=max(agreement),
        flagged=flags,
        sensitivity=comparison,
    )


def gap_loss(records, scale):
    studies = defaultdict(list)
    for study, p, lo, hi in records:
        studies[study].append(max(lo - scale * p, 0.0, scale * p - hi))
    return {k: mean(v) for k, v in studies.items()}


def training_scale(records):
    # Piecewise linear interval MAE reaches a minimum at 0 or a positive breakpoint.
    if not records:
        return 1.0
    breaks = {
        bound / p for _, p, lo, hi in records if p > 0 for bound in [lo, hi] if np.isfinite(bound)
    }
    return min(sorted({0.0, *breaks}), key=lambda s: mean(gap_loss(records, s).values()))


def assay_check(db):
    q = db.execute("""select * from assays where task_id='enzyme_residual_activity_after_alkali'
                    order by observation_id""")
    names = [row[0] for row in q.description]
    rows = [Assay(**dict(zip(names, row, strict=True))) for row in q.fetchall()]
    groups = sorted({r.group_id for r in rows})

    def forecasts(test, exclude):
        held = [r for r in rows if r.group_id == test]
        if not list(pairs(held)):
            return []
        model = fit([r for r in rows if r.group_id not in exclude], "interaction", 0.1)
        p = [predict(model, r)["primary"] for r in held]
        return [(held[i].study_id, p[i] - p[j], lo, hi) for i, j, lo, hi in pairs(held)]

    original, adjusted, scales = [], [], []
    for test in groups:
        held = forecasts(test, {test})
        if not held:
            continue
        inner = [v for g in groups if g != test for v in forecasts(g, {test, g})]
        scale = training_scale(inner)
        scales.append(scale)
        original.extend(held)
        adjusted.extend((s, scale * p, lo, hi) for s, p, lo, hi in held)
    before = gap_loss(original, 1.0)
    after = gap_loss(adjusted, 1.0)
    return dict(
        pairs=len(original),
        contributing_groups=len(scales),
        studies=len(before),
        median_abs_prediction_pp=median(abs(v[1]) for v in original),
        median_min_gap_pp=median(v[2] for v in original),
        predictions_below_one_pp=sum(abs(v[1]) < 1 for v in original),
        zero_mae_pp=mean(gap_loss(original, 0.0).values()),
        original_mae_pp=mean(before.values()),
        scaled_mae_pp=mean(after.values()),
        scales=scales,
        by_study_pp={s: [before[s], after[s]] for s in sorted(before)},
    )


def binding_check(db, stored):
    """Sensitivity to the choice of baseline, with identical held-out treatment pairs."""
    rows = db.execute("""select a.sample,b.sample,a.ph,b.ph,a.temperature_c,c.functional_delta,
        c.chemical_delta
        from triplet_changes c join triplets a on a.study_id=c.study_id
        and a.sample=c.reference_id join triplets b on b.study_id=c.study_id
        and b.sample=c.target_id where c.study_id='10.1016/j.ijbiomac.2026.152614'
        and c.comparison='ph' and not c.cross_design order by 3,4,1""").fetchall()
    if [list(r[:2]) for r in rows] != stored["samples"] or len(rows) != 32:
        raise ValueError("Treatment pair mismatch")
    x = np.array([r[2:5] for r in rows])
    y = np.array([r[5] for r in rows])
    targets = np.array([[r[6], r[5], r[5]] for r in rows])
    blocks = np.array(stored["transition"])
    pilot = json.loads((PREVIOUS / "feasibility/results.json").read_text())
    out = {}
    for split, key in [("transition", "ph"), ("design", "design")]:
        groups = np.array(stored[split])
        scores = {}
        for name, cols in [
            ("mean", []),
            ("temperature", [2]),
            ("high_ph", [1]),
            ("both_ph", [0, 1]),
            ("high_ph_temperature", [1, 2]),
            ("high_ph_temperature_aux_N30", [1, 2]),
            ("high_ph_temperature_aux_binding", [1, 2]),
            ("both_ph_temperature", [0, 1, 2]),
        ]:
            errors = {}
            for group in sorted(set(groups)):
                test = groups == group
                if "_aux_" in name:
                    channel = 0 if name.endswith("N30") else 1
                    p = bench.auxiliary(x[:, cols], targets, ~test, test, blocks, [channel])
                elif cols:
                    p = bench.ridge(x[~test][:, cols], y[~test], x[test][:, cols])
                else:
                    p = y[~test].mean()
                errors[group] = np.mean(abs(p - y[test]))
            scores[name] = dict(mae_pp=mean(errors.values()), folds=errors)
        old = pilot["single_material"]["diagnostic_only"][key]["predicted_N30"]
        scores["predicted_N30_only_previous"] = dict(
            mae_pp=old["macro_mae_pp"], folds=old["fold_mae_pp"]
        )
        # Keep a pH block intact across all outer folds. Only the training labels are used.
        for block in set(blocks):
            if len(set(groups[blocks == block])) != 1:
                raise ValueError("Permutation block crosses a held-out group")
        rng = np.random.default_rng(20261218)
        permuted = []
        for _ in range(200):
            shuffled = targets.copy()
            for block in sorted(set(blocks)):
                ids = blocks == block
                shuffled[ids, 0] = rng.permutation(targets[ids, 0])
            errors = []
            for group in sorted(set(groups)):
                test = groups == group
                p = bench.auxiliary(x[:, [1, 2]], shuffled, ~test, test, blocks, [0])
                errors.append(np.mean(abs(p - y[test])))
            permuted.append(mean(errors))
        scores["aux_N30_within_block_shuffle"] = dict(
            draws=len(permuted),
            median_mae_pp=median(permuted),
            as_good_or_better=sum(
                m <= scores["high_ph_temperature_aux_N30"]["mae_pp"] for m in permuted
            ),
        )
        out[split] = scores
    return out


def analyze():
    previous = json.loads((PREVIOUS / "multienvironment/results.json").read_text())
    if digest(DATABASE) != previous["snapshot"] or previous["snapshot"] != bench.LOCK:
        raise ValueError("Expected the frozen v0.5 snapshot")
    with TemporaryDirectory() as tmp, duckdb.connect(str(DATABASE), read_only=True) as db:
        temp = Path(tmp)
        base = bench.thermal(db, temp)
        for mode in MODES:
            np.testing.assert_allclose(base[mode]["mae"], previous["thermal"][mode]["mae"])
        heat = thermal_check(db, json.loads((temp / "heldout.json").read_text()))
        enzyme = assay_check(db)
        ref = previous["enzymes"]["enzyme_residual_activity_after_alkali"]
        np.testing.assert_allclose(
            enzyme["original_mae_pp"], ref["interaction_0.1"]["gap_interval_mae"]
        )
        original = bench.chemistry(db, temp)
        chem = binding_check(db, json.loads((temp / "chemistry.json").read_text()))
        for name, scores in chem.items():
            np.testing.assert_allclose(scores["mean"]["mae_pp"], original[name]["mean"]["mae"])
    return {
        "stage": "exploratory_development",
        "db_sha256": bench.LOCK,
        "thermal": heat,
        "activity": enzyme,
        "binding": chem,
    }


if __name__ == "__main__":
    print(json.dumps(analyze(), indent=2, allow_nan=False, default=lambda value: value.item()))
