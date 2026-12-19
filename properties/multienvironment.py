"""Locked retrospective development benchmark. Only upstream train Tm labels enter fitting."""

import argparse
import csv
import json
from collections import Counter, defaultdict
from itertools import combinations
from pathlib import Path
from time import perf_counter

import duckdb
import numpy as np

from .catalog import SOURCES
from .database import Assay, digest, validate_groups
from .train import AA, fit, metrics, pairs, predict, spans

LOCK = "66e25f53502b709188e3f1c5a08f2c6020d25cdd20a147ef31b570271ead3a6c"
ROOT = Path("outputs/properties")
REPORT = Path(__file__).resolve().parents[1] / "evaluations/2026-12-17/multienvironment"
KEY = (
    "split cluster parent pmid method measure buffer temperature concentration ion ion_conc state"
).split()


def save(path, data):
    path.write_text(json.dumps(data, ensure_ascii=False, allow_nan=False, indent=2) + "\n")


def components(rows):
    """Close over sources, upstream clusters and shared chains before pairing."""
    roots = {}

    def root(k):
        while roots.setdefault(k, k) != k:
            roots[k] = roots[roots[k]]
            k = roots[k]
        return k

    for _split, cluster, parent, pmid, child in rows:
        keys = [
            root((kind, v))
            for kind, v in zip(
                ("cluster", "chain", "paper", "chain"), (cluster, parent, pmid, child), strict=True
            )
            if v
        ]
        for k in keys:
            roots[k] = min(keys)
    return {v: ":".join(root(k)) for k in roots for kind, v in [k] if kind == "chain"}


def inventory(db):
    where = """from stability where endpoint='tm' and review_status='context_complete'
        and parent_hash<>child_hash and pmid is not null
        and lower(trim(buffer_norm)) not in ('','unknown')
        and lower(trim(method_norm)) not in ('','unknown')
        and lower(trim(measure_norm)) not in ('','unknown')"""
    groups = components(
        db.execute("select split,cluster_id,parent_hash,pmid,child_hash " + where).fetchall()
    )
    rows = db.execute(
        """select split,cluster_id,parent_hash,pmid,method_norm,measure_norm,
        buffer_norm,exp_temperature,buffer_conc_raw,ion_raw,ion_conc_raw,state,
        child_hash,ph,wt_residue,mut_residue,position,source_row,matches_reference
        """
        + where
        + " order by all"
    ).fetchall()
    cells = defaultdict(lambda: defaultdict(list))
    mutations = {}
    held = set()
    for row in rows:
        key = row[:12]
        child, ph, wt, mut, pos, index, valid = row[12:]
        if key[0] != "train":
            held.add(groups[key[2]])
        if not valid or mutations.setdefault(child, (wt, mut, pos)) != (wt, mut, pos):
            raise ValueError("Ambiguous mutation")
        cells[key, child][ph].append(index)
    panels = defaultdict(list)
    categories = defaultdict(lambda: defaultdict(list))
    for (key, child), reads in cells.items():
        for ph, ids in reads.items():
            categories[key[:8], child][ph].extend(ids)
    category_panels = defaultdict(list)
    for (key, child), reads in categories.items():
        for low, high in combinations(sorted(reads), 2):
            category_panels[key, low, high].append(child)
    for (key, child), reads in cells.items():
        for low, high in combinations(sorted(reads), 2):
            panels[key, low, high].append(child)
    records = []
    for (key, low, high), children in panels.items():
        group = groups[key[2]]
        for a, b in combinations(sorted(children), 2):
            ids = [cells[key, c][p] for p in (low, high) for c in (a, b)]
            ma, mb = mutations[a], mutations[b]
            reason = (
                "missing_concentration"
                if not key[8]
                else "reserved"
                if group in held
                else "multiple_rows"
                if any(len(i) != 1 for i in ids)
                else "development"
            )
            records.append(
                dict(
                    **dict(zip(KEY, key, strict=True)),
                    group=group,
                    low=low,
                    high=high,
                    a=a,
                    b=b,
                    ma=ma,
                    mb=mb,
                    same_type=ma[:2] == mb[:2] and ma[2] != mb[2],
                    rows=ids,
                    status=reason,
                )
            )
    matched = {(tuple(r[k] for k in KEY[:8]), r["low"], r["high"], r["a"], r["b"]) for r in records}
    for (key, low, high), children in category_panels.items():
        for a, b in combinations(sorted(children), 2):
            if (key, low, high, a, b) not in matched:
                records.append(
                    dict(
                        **dict(zip(KEY[:8], key, strict=True)),
                        group=groups[key[2]],
                        low=low,
                        high=high,
                        a=a,
                        b=b,
                        status="context_mismatch",
                        rows=[categories[key, c][p] for p in (low, high) for c in (a, b)],
                    )
                )
    return records


def windows(db, rows):
    source = "raw/data/subsets/mutation_tm/train.parquet"
    path = ROOT / "v4" / source
    if not path.exists():
        return None
    if digest(path) != SOURCES[source]:
        raise ValueError("Unexpected parent sequences")
    sequences = dict(
        db.execute(
            "select distinct sha256(sequence),sequence from read_parquet(?)", [str(path)]
        ).fetchall()
    )

    def encode(seq, m):
        wt, _, pos = m
        if seq[pos - 1] != wt:
            raise ValueError("Position mismatch")
        local = seq[max(0, pos - 4) : pos - 1] + seq[pos : pos + 3]
        return np.array([local.count(a) / 6 for a in AA])

    contrasts = []
    for r in rows:
        seq = sequences[r["parent"]]
        contrasts.append((r["high"] - r["low"]) * (encode(seq, r["ma"]) - encode(seq, r["mb"])))
    return np.stack(contrasts)


def features(ma, mb, lo, hi, mode):
    """Contrast of two substitution encodings times change in pH basis."""

    def encode(m):
        wt, mut, pos = m
        if wt not in set(AA) or mut not in set(AA) or wt == mut or type(pos) is not int or pos < 1:
            raise ValueError("Invalid substitution")
        alphabet = ("DE", "KR", "H", "NQST", "AVILMFWY", "CGP") if mode == "rule" else AA
        x = [int(mut in s) - int(wt in s) for s in alphabet]
        return np.array(x)

    def basis(p):
        return np.array([p, max(0, p - 5), max(0, p - 7)]) if mode == "spline" else np.array([p])

    return np.outer(basis(hi) - basis(lo), encode(ma) - encode(mb)).ravel()


def reduce_groups(records, values):
    panels = defaultdict(list)
    for r, v in zip(records, values, strict=True):
        panels[r["group"], r["panel"]].append(v)
    groups = defaultdict(list)
    for (g, _), vs in panels.items():
        groups[g].append(float(np.mean(vs)))
    return {g: float(np.mean(v)) for g, v in groups.items()}


def macro(records, v):
    return float(np.mean(list(reduce_groups(records, v).values())))


def train_d(rows, x, y):
    n = Counter(r["panel"] for r in rows)
    panels = Counter(dict((r["panel"], r["group"]) for r in rows).values())
    weights = np.array([1 / (n[r["panel"]] * panels[r["group"]]) for r in rows])
    return np.linalg.solve(x.T @ (weights[:, None] * x) + np.eye(x.shape[1]), x.T @ (weights * y))


def score(model, ma, mb, lo, hi):
    if not np.isfinite([lo, hi]).all() or not model["min_ph"] <= lo < hi <= model["max_ph"]:
        return dict(abstain="outside ordered training pH range")
    x = features(ma, mb, lo, hi, model["mode"])
    d = float(x @ model["weights"])
    q = model["radius"]
    reason = (
        "indistinguishable features"
        if not x.any()
        else "interval includes zero"
        if abs(d) <= q
        else None
    )
    return dict(
        D_celsius=d,
        interval=[d - q, d + q],
        abstain=reason,
        gap_change=None if reason else ("increases" if d > 0 else "decreases"),
    )


def thermal(db, out):
    records = inventory(db)
    save(out / "inventory.json", records)
    sources = defaultdict(Counter)
    for r in records:
        sources[r["pmid"]][r["status"]] += 1
    with (REPORT.parent / "feasibility/tm_review.csv").open() as stream:
        queue = list(csv.DictReader(stream))
    if set(sources) != {r["pmid"] for r in queue}:
        raise ValueError("Source list drift")
    for paper in queue:
        counts = sources[paper["pmid"]]
        if sum(counts.values()) != int(paper["category_all_ph"]) or counts["development"] + counts[
            "reserved"
        ] != int(paper["buffer_concentration_all_ph"]):
            raise ValueError("Source counts changed")
    save(out / "sources.json", sources)
    # Read only selected upstream training rows after closing groups.
    rows = [r for r in records if r["status"] == "development"]
    ids = sorted({i for r in rows for (i,) in r["rows"]})
    labels = dict(
        db.execute(
            """select source_row,reported_value from stability
      where endpoint='tm' and split='train' and source_row in (select unnest(?))""",
            [ids],
        ).fetchall()
    )
    panels = {}
    for r in rows:
        key = tuple(r[k] for k in KEY + ["low", "high"])
        r["panel"] = panels.setdefault(key, len(panels))
        a, b, c, d = [labels[i] for (i,) in r["rows"]]
        r.update(g_low=a - b, g_high=c - d, D=(c - d) - (a - b))
    y = np.array([r["D"] for r in rows])
    groups = np.array([r["group"] for r in rows])
    folds = sorted(set(groups))
    if len(folds) < 3 or not np.isfinite(y).all():
        raise ValueError("Insufficient valid groups")
    summary = dict(
        status=dict(Counter(r["status"] for r in records)),
        strict_same_type=sum(r["same_type"] for r in records if r.get("concentration")),
        panels=len(panels),
        groups=len(folds),
    )
    window = windows(db, rows)
    modes = ["zero", "linear", "rule", "spline", "permuted"]
    if window is not None:
        modes.append("window")
    else:
        summary["window"] = dict(abstain="training parquet unavailable")
    for mode in modes:
        name = "spline" if mode == "permuted" else mode
        x = np.stack([features(r["ma"], r["mb"], r["low"], r["high"], name) for r in rows])
        if mode == "window":
            x = np.column_stack([x, window])
        if mode == "zero":
            x *= 0
        rng = np.random.default_rng(1217)
        pred = np.zeros(len(y))
        radii = np.zeros(len(y))

        def learn(mask, mode=mode, rng=rng, x=x):
            target = y[mask]
            if mode == "permuted":
                target = rng.permutation(target)
            return train_d([r for r, m in zip(rows, mask, strict=True) if m], x[mask], target)

        deleted = defaultdict(list)
        for g in folds:
            test = groups == g
            pred[test] = x[test] @ learn(~test)
            # Group maxima from inner held-out residuals. Descriptive, no coverage guarantee.
            errors = []
            for h in folds:
                if h != g:
                    val = groups == h
                    residual = abs(y[val] - x[val] @ learn(~(test | val)))
                    errors.append(max(residual))
                    deleted[g].append(macro([r for r in rows if r["group"] == h], residual))
            radii[test] = np.quantile(errors, 0.9, method="higher")
        err = abs(y - pred)
        by = reduce_groups(rows, err)
        summary[mode] = dict(
            mae=macro(rows, err),
            groups=by,
            coverage=macro(rows, err <= radii),
            width=macro(rows, 2 * radii),
            decided=macro(rows, abs(pred) > radii),
            drop_group={g: float(np.mean(deleted[g])) for g in folds},
        )
        for r, p, q in zip(rows, pred, radii, strict=True):
            r[mode] = [float(p), float(q)]
        if mode == "spline":
            save(
                out / "model.json",
                dict(
                    mode=mode,
                    weights=learn(np.ones(len(y), bool)).tolist(),
                    min_ph=min(r["low"] for r in rows),
                    max_ph=max(r["high"] for r in rows),
                    radius=float(
                        np.quantile([max(err[groups == g]) for g in folds], 0.9, method="higher")
                    ),
                    snapshot=LOCK,
                ),
            )
    save(out / "heldout.json", rows)
    return summary


def calibrate_activity(rows, groups):
    """Outer-fold intervals from inner group maxima of distance to observed bounds."""
    if len(groups) < 3:
        return dict(abstain="fewer than three groups")
    forecasts = {}
    coverage = []
    widths = []
    for g in groups:
        training = [r for r in rows if r.group_id != g]
        testing = [r for r in rows if r.group_id == g]
        errors = []
        for h in groups:
            if h == g:
                continue
            inner = fit([r for r in training if r.group_id != h], "interaction", 0.1)
            distances = []
            for r in training:
                if r.group_id == h:
                    p = predict(inner, r)["primary"]
                    lo, hi = spans(r)
                    distances.append(max(lo - p, p - hi, 0))
            errors.append(max(distances))
        q = float(np.quantile(errors, 0.9, method="higher"))
        model = fit(training, "interaction", 0.1)
        covered = []
        for r in testing:
            p = predict(model, r)["primary"]
            lo, hi = spans(r)
            covered.append(p + q >= lo and p - q <= hi)
            forecasts[r.observation_id] = dict(
                prediction=p,
                interval=[p - q, p + q],
                ph=r.ph,
                temperature_c=r.temperature_c,
                duration_h=r.duration_h,
                exposure=r.exposure_id,
                readout=r.readout_id,
            )
        coverage.append(float(np.mean(covered)))
        widths.append(2 * q)
    return dict(
        forecasts=forecasts, coverage=float(np.mean(coverage)), width=float(np.mean(widths))
    )


def enzymes(db, out):
    cursor = db.execute("select * from assays order by observation_id")
    keys = [c[0] for c in cursor.description]
    data = [Assay(**dict(zip(keys, r, strict=True))) for r in cursor.fetchall()]
    validate_groups(data)
    results = {}
    for task in sorted({r.task_id for r in data}):
        rows = [r for r in data if r.task_id == task]
        groups = sorted({r.group_id for r in rows})
        calibration = calibrate_activity(rows, groups)
        save(out / f"{task}_intervals.json", calibration)
        results[task] = {"intervals": {k: v for k, v in calibration.items() if k != "forecasts"}}
        for mode, rank in [
            ("condition", 0),
            ("composition", 0),
            ("interaction", 0),
            ("interaction", 0.1),
        ]:
            estimates = {}
            for group in groups:
                model = fit([r for r in rows if r.group_id != group], mode, rank)
                for r in rows:
                    if r.group_id == group:
                        estimates[r.observation_id] = predict(model, r)["primary"]
            name = f"{mode}_{rank}"
            p = [estimates[r.observation_id] for r in rows]
            results[task][name] = metrics(rows, p)
            save(
                out / f"{task}_{name}.json",
                dict(
                    heldout=estimates,
                    model=fit(rows, mode, rank),
                    folds={r.observation_id: r.group_id for r in rows},
                    gaps=[
                        dict(
                            a=rows[i].observation_id,
                            b=rows[j].observation_id,
                            predicted=p[i] - p[j],
                            error=max(lo - p[i] + p[j], 0, p[i] - p[j] - hi),
                        )
                        for i, j, lo, hi in pairs(rows)
                    ],
                ),
            )
    return results


def ridge(x, y, z):
    sd = x.std(0)
    keep = sd > 1e-8
    a, b = [(v[:, keep] - x.mean(0)[keep]) / sd[keep] for v in (x, z)]
    return y.mean() + b @ np.linalg.solve(a.T @ a + np.eye(a.shape[1]), a.T @ (y - y.mean()))


def auxiliary(x, targets, train, test, blocks, channels, shuffle=False):
    """Cross-fit within the outer training partition. Keep the direct path."""
    columns = [x]
    rng = np.random.default_rng(1217)
    for channel in channels:
        y = targets[:, channel].copy()
        proxy = np.full(len(y), np.nan)
        levels = sorted(set(blocks[train]))
        if len(levels) < 2:
            raise ValueError("No inner folds")
        if shuffle:
            for level in levels:
                idx = train & (blocks == level)
                y[idx] = rng.permutation(y[idx])
        for level in levels:
            fit_idx = train & (blocks != level)
            val = train & (blocks == level)
            proxy[val] = ridge(x[fit_idx], y[fit_idx], x[val])
        proxy[test] = ridge(x[train], y[train], x[test])
        columns.append(proxy[:, None])
    design = np.column_stack(columns)
    return ridge(design[train], targets[train, 2], design[test])


def chemistry(db, out):
    rows = db.execute("""select a.sample,b.sample,a.ph,b.ph,a.temperature_c,a.context_json,
        c.chemical_delta,c.physical_delta,c.functional_delta
        from triplet_changes c join triplets a on a.study_id=c.study_id
        and a.sample=c.reference_id join triplets b on b.study_id=c.study_id
        and b.sample=c.target_id where c.study_id='10.1016/j.ijbiomac.2026.152614'
        and a.linkage='documented_split' and b.linkage=a.linkage
        and c.comparison='ph' and not c.cross_design and a.ph<b.ph
        and a.temperature_c=b.temperature_c and a.context_json=b.context_json
        and a.duration_h=b.duration_h order by 3,4,1""").fetchall()
    if len(rows) != 32 or len({s for r in rows for s in r[:2]}) != 64:
        raise ValueError("Unexpected sample mapping")
    blocks, design, x = [], [], []
    for _, _, lo, hi, temp, context, *_ in rows:
        env = json.loads(context)
        blocks.append(f"{lo}->{hi}")
        design.append(env["design"])
        x.append(
            [
                lo,
                hi,
                temp,
                env["tbhp_pct"],
                env["glucose_m"],
                env["lux"],
                int(env["design"] == "harsh"),
            ]
        )
    x = np.array(x)
    targets = np.array([r[-3:] for r in rows])
    report = {}
    predictions = {}
    for split, groups in [("transition", blocks), ("design", design)]:
        report[split] = {}
        for name, channels in [
            ("mean", []),
            ("direct", []),
            ("quadratic", []),
            ("N30", [0]),
            ("SEC", [1]),
            ("both", [0, 1]),
            ("shuffle", [0, 1]),
        ]:
            estimates = np.zeros(len(rows))
            errors = {}
            for group in sorted(set(groups)):
                test = np.array(groups) == group
                if name == "mean":
                    estimates[test] = targets[~test, 2].mean()
                else:
                    features = x
                    if name == "quadratic":
                        i, j = np.triu_indices(x.shape[1])
                        features = np.column_stack([x, x[:, i] * x[:, j]])
                    estimates[test] = auxiliary(
                        features,
                        targets,
                        ~test,
                        test,
                        np.array(blocks),
                        channels,
                        name == "shuffle",
                    )
                errors[group] = float(np.mean(abs(estimates[test] - targets[test, 2])))
            report[split][name] = dict(mae=float(np.mean(list(errors.values()))), folds=errors)
            predictions[split + "_" + name] = estimates.tolist()
    save(
        out / "chemistry.json",
        dict(
            samples=[r[:2] for r in rows], transition=blocks, design=design, predictions=predictions
        ),
    )
    return report


def pressure(db, out):
    """Two readouts, one protocol per axis. Never pool the WT preparations."""
    source = REPORT / "rnase.csv"
    if digest(source) != "c2a2f427f9b0b5fec9cb2af865e61bea4523bfbaeaa8638dddf1de089e78192b":
        raise ValueError("Table 2 changed")
    with source.open() as stream:
        variants = list(csv.DictReader(stream))[2:]

    def discordant(a, b):
        return [
            [i["protein"], j["protein"]]
            for i, j in combinations(variants, 2)
            if (float(i[a]) - float(j[a])) * (float(i[b]) - float(j[b])) < 0
        ]

    return dict(
        pmid="11274463",
        variants=len(variants),
        pairs=45,
        pressure_band_disagreement=discordant("amide_MPa", "tyr_MPa"),
        thermal_band_disagreement=discordant("amide_C", "tyr_C"),
        axis_disagreement=discordant("amide_MPa", "amide_C"),
    )


def run(database, out):
    if digest(database) != LOCK:
        raise ValueError("Unexpected v0.5 snapshot")
    out.mkdir(parents=True, exist_ok=True)
    summary = dict(snapshot=LOCK, stage="development")
    costs = {}
    with duckdb.connect(str(database), read_only=True) as db:
        for fn in (thermal, enzymes, chemistry, pressure):
            start = perf_counter()
            summary[fn.__name__] = fn(db, out)
            costs[fn.__name__] = perf_counter() - start
    save(out / "summary.json", summary)
    save(out / "seconds.json", costs)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--database", type=Path, default=ROOT / "v5/local/properties.duckdb")
    parser.add_argument("--out", type=Path, default=ROOT / "multienvironment")
    parser.add_argument("--compare", type=Path, help="JSON with ma, mb, lo, hi")
    args = parser.parse_args()
    if args.compare:
        print(
            json.dumps(
                score(
                    json.loads((args.out / "model.json").read_text()),
                    **json.loads(args.compare.read_text()),
                )
            )
        )
    else:
        run(args.database, args.out)
