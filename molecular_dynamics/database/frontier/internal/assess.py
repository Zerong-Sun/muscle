"""Held-out multi-protein evaluation on intact, consistently indexed single chains.
All coordinates in nm. evaluate() requires NumPy; diagnose() also requires SciPy.
No reference data is loaded here and no files are written.
"""
from itertools import combinations
import numpy as np


PRIMARY = ("native_mae", "near_new_mae", "rmsf_mae_nm", "rg_mae_nm")
ATOL = 1e-12


def _coordinates(values, shape):
    a = np.asarray(values, dtype=float)
    if not (a.ndim == 3 and len(a) and a.shape[1:] == shape and np.isfinite(a).all()):
        raise ValueError(f"Expected finite coordinates of shape (frames, {shape[0]}, 3)")
    return a


def _geometry(frames, template, i, j):
    x = frames - frames.mean(axis=1, keepdims=True)
    left, _, right = np.linalg.svd(x.transpose(0, 2, 1) @ template)
    left[:, :, -1] *= np.sign(np.linalg.det(left @ right))[:, None]
    aligned = x @ (left @ right)
    rg = np.sqrt(np.mean(np.sum(x*x, axis=2), axis=1))
    # Chunk distance calculations; retain contact bits rather than all distances.
    contacts = np.empty((len(frames), len(i)), dtype=bool)
    chunk = max(1, 500_000//max(1, len(i)))
    for a in range(0, len(frames), chunk):
        part = frames[a:a+chunk]
        contacts[a:a+chunk] = np.linalg.norm(part[:, i]-part[:, j], axis=2) < .8
    return aligned, contacts, rg


def _observables(geom, w):
    aligned, contacts, rg = geom
    mean = np.sum(w[:, None, None] * aligned, axis=0)
    rmsf = np.sqrt(np.sum(w[:, None] * np.sum((aligned-mean)**2, axis=2), axis=0))
    occ = np.sum(w[:, None]*contacts, axis=0).clip(0., 1.)
    return dict(rmsf=rmsf, occ=occ, center=float(w @ rg), rg=rg, w=w)


def _setup(initial, frames, refs):
    base = np.asarray(initial, dtype=float)
    if base.ndim != 2 or base.shape[1] != 3 or not len(base) or not np.isfinite(base).all():
        raise ValueError("Expected finite initial C-alpha coordinates (residues, 3)")
    # Sequence separation >= 4. Retain no pairs beyond the initial cutoff.
    row, col = [], []
    for i in range(len(base)-4):
        near = np.flatnonzero(np.linalg.norm(base[i+4:]-base[i], axis=-1) < .95)
        row.extend([i]*len(near))
        col.extend(near+i+4)
    i, j = np.asarray(row, dtype=int), np.asarray(col, dtype=int)
    d = np.linalg.norm(base[i]-base[j], axis=-1)
    masks = {"native":d < .8, "near_new":d >= .8}
    template = base-base.mean(0)
    geom = _geometry(_coordinates(frames, base.shape), template, i, j)
    obs = []
    for ref in refs:
        arr = _coordinates(ref, base.shape)
        obs.append(_observables(_geometry(arr, template, i, j), np.full(len(arr), 1/len(arr))))
    if len(obs) < 2:
        raise ValueError("Provide at least two independent reference trajectories, excluding t=0")
    return i, j, d, masks, geom, obs


def _w1(a, b):
    x = np.r_[a["rg"], b["rg"]]
    w = np.r_[a["w"], -b["w"]]
    order = np.argsort(x)
    return float(np.abs(w[order].cumsum()[:-1]) @ np.diff(x[order]))


def _compare(a, b, masks):
    err = np.abs(a["occ"]-b["occ"])
    row = {}
    for label, group in masks.items():
        values = err[group]
        row[label+"_mae"] = values.mean() if len(values) else None
        row[label+"_max"] = values.max() if len(values) else None
        row[label+"_large_fraction"] = (values >= .25-ATOL).mean() if len(values) else None
        row[label+"_global_abs"] = abs((a["occ"][group]-b["occ"][group]).mean()) if len(values) else None
    diff = abs(a["rmsf"]-b["rmsf"])
    row.update(rmsf_mae_nm=diff.mean(), rmsf_max_nm=diff.max(),
               rg_mae_nm=abs(a["center"]-b["center"]), rg_w1_nm=_w1(a,b))
    return row


def _region(label, mask, diff, pred, mean_ref):
    if not mask.any():
        return {label+"_rmsf_"+key: None for key in
                ("pred_nm", "ref_nm", "under_nm", "ratio", "under_fraction", "mae_nm")}
    value, baseline = float(pred[mask].mean()), float(mean_ref[mask].mean())
    return {label+"_rmsf_pred_nm": value, label+"_rmsf_ref_nm": baseline,
            label+"_rmsf_under_nm": baseline-value,
            label+"_rmsf_ratio": value/baseline if baseline>ATOL else None,
            label+"_rmsf_under_fraction": float((mean_ref[mask]>pred[mask]+ATOL).mean()),
            label+"_rmsf_mae_nm": float(diff[mask].mean())}


def evaluate(initial, frames, weights, refs):
    """Return flat summary, per-contact records and per-residue records.

    Inputs are nm, shaped (n,3), (m,n,3), (m,), and a list of (f,n,3)
    arrays in the same residue order. All reference frames must exclude t=0.
    """
    i, j, d, masks, geom, obs = _setup(initial, frames, refs)
    w = np.asarray(weights, dtype=float)
    if (w.shape != (len(geom[0]),) or not np.isfinite(w).all() or (w<0).any()
            or not np.isfinite(w.sum()) or w.sum()<=0):
        raise ValueError("Expected one nonnegative finite weight per frame, positive sum")
    w = w/w.sum()
    pred = _observables(geom, w)
    rows = dict(frames=len(w), reference_runs=len(obs), weight_effective_frames=1/float(w@w),
                native_pairs=int(masks["native"].sum()), near_new_pairs=int(masks["near_new"].sum()),
                rg_mean_nm=pred["center"], ref_rg_mean_nm=float(np.mean([r["center"] for r in obs])))
    for prefix, comparisons in (("", ((pred, r) for r in obs)), ("ref_", combinations(obs, 2))):
        vals = [_compare(a, b, masks) for a, b in comparisons]
        for key in vals[0]:
            rows[prefix+key] = float(np.mean([v[key] for v in vals])) if vals[0][key] is not None else None
    for key in PRIMARY:
        rows["pass_"+key] = int(rows[key] is not None and rows[key] <= rows["ref_"+key]+ATOL)
    rows["pass_all"] = int(all(rows["pass_"+key] for key in PRIMARY))

    ref_indices = list(combinations(range(len(obs)), 2))
    def detail(key, k):
        val = float(pred[key][k])
        data = np.array([r[key][k] for r in obs])
        return dict(prediction=val, **{f"ref_{u}":float(a) for u,a in enumerate(data)},
                    signed_delta=val-float(data.mean()), mae=float(abs(data-val).mean()),
                    ref_mae=float(np.mean([abs(data[u]-data[v]) for u,v in ref_indices])))

    pairs, residues = [], []
    frozen = geom[1].min(0) == geom[1].max(0)
    for label, mask in masks.items():
        hidden = 0.
        for k in np.flatnonzero(mask):
            detail_row = detail("occ", k)
            floor = detail_row["mae"] if frozen[k] else 0.
            hidden += floor
            pairs.append(dict(scope=label, i=int(i[k]+1), j=int(j[k]+1), initial_nm=float(d[k]),
                              unanimous=int(frozen[k]), hidden_mae=floor, **detail_row))
        rows[label+"_hidden_mae"] = float(hidden/mask.sum()) if mask.any() else None
        rows[label+"_unanimous"] = int(frozen[mask].sum())
    pos = np.arange(len(pred["rmsf"]))
    end = (pos<3) | (pos>=len(pos)-3)
    y = np.stack([r["rmsf"] for r in obs])
    diff = abs(pred["rmsf"]-y).mean(0)
    for label, mask in (("terminal", end), ("internal", ~end)):
        rows.update(_region(label, mask, diff, pred["rmsf"], y.mean(0)))
    for k in pos:
        residues.append(dict(residue=int(k+1), terminal=int(end[k]), **detail("rmsf", k)))
    return rows, pairs, residues


def _lp(x, y, groups, benchmark):
    """Linear minimax LP with an independently bounded dual witness."""
    from scipy import sparse
    from scipy.optimize import linprog
    # Columns of x and y are contact indicators and final scalar Rg. One set
    # of weights must work for all classes, residues and independent runs.
    nr, m, p = len(y), len(x), x.shape[1]
    reference = y.ravel()
    scale = np.maximum(benchmark, 1e-6)
    counts = np.tile(groups, (1, nr)).astype(float)
    counts /= counts.sum(axis=1, keepdims=True)
    X = sparse.kron(np.ones((nr, 1)), x.T, format="csr")
    eye = sparse.eye(nr*p, format="csr")
    A = sparse.bmat([[X, -eye, None], [-X, -eye, None],
                     [None, sparse.csr_matrix(counts), sparse.csr_matrix(-scale[:,None])]],
                    format="csr")
    b = np.r_[reference, -reference, benchmark-scale]
    eq = np.r_[np.ones(m), np.zeros(nr*p+1)][None]
    res = linprog(np.r_[np.zeros(A.shape[1]-1), 1.], A_ub=A, b_ub=b,
                  A_eq=eq, b_eq=[1.], bounds=(0, None), method="highs",
                  options={"primal_feasibility_tolerance":1e-9, "dual_feasibility_tolerance":1e-9})
    if not res.success:
        raise RuntimeError("Cannot resolve common-weight diagnostic: "+res.message)
    w = res.x[:m].clip(min=0)
    w /= w.sum()
    achieved = counts @ np.abs(X@w - reference)
    upper = 1. + np.max((achieved-benchmark)/scale)
    # For every w in the simplex, v.(Xw-y) <= beta.loss, if |v| <= beta.counts.
    # Therefore min(X.T@v)-v.y-beta.b is a lower bound for the minimax excess.
    # Reconstruct a valid witness even when solver multipliers have slight noise.
    a, bneg, beta = np.split(-res.ineqlin.marginals, [nr*p, 2*nr*p])
    beta = beta.clip(min=0)
    z = beta@scale
    lower = 0.
    if z > 0:
        beta /= z
        cap = beta @ counts
        v = np.clip((a-bneg)/z, -cap, cap)
        lower = max(0., 1. + (X.T@v).min() - v@reference - beta@benchmark)
    if lower > upper + 1e-7:
        raise ArithmeticError("Inconsistent dual and primal bounds")
    return float(lower), float(upper), bool(np.all(achieved<=benchmark+ATOL))


def diagnose(initial, frames, refs):
    """Post hoc bounds only. The solver's weights must not be used in generation."""
    _, _, _, masks, geom, obs = _setup(initial, frames, refs)
    xyz, contacts, rg = geom
    # Variance about the weighted mean cannot exceed squared radius about any center.
    # A second bound uses variance = (1/2) sum_ij w_i w_j ||p_i-p_j||^2.
    radius = np.linalg.norm(xyz-xyz.mean(0), axis=2).max(0)
    diameter = np.linalg.norm(np.ptp(xyz, axis=0), axis=1)
    if len(xyz) <= 128:
        diameter = np.maximum.reduce([np.linalg.norm(xyz-u,axis=2).max(0) for u in xyz])
    cap = np.minimum(radius, diameter*np.sqrt(.5*(1-1/len(xyz))))
    ref = np.stack([a["rmsf"] for a in obs])
    lower = float(np.mean(abs(ref-np.minimum(np.median(ref, axis=0), cap))))
    bench = float(np.mean([abs(a-b).mean() for a,b in combinations(ref,2)]))
    out = dict(rmsf_lower_nm=lower, ref_rmsf_nm=bench,
               rmsf_ratio=lower/bench if bench>ATOL else None,
               impossible_rmsf=int(lower>bench+ATOL))
    if not all(mask.any() for mask in masks.values()):
        return dict(**out, lp_lower=None, lp_upper=None, impossible_3=None,
                    feasible_3=None, impossible=1 if out["impossible_rmsf"] else None)
    x = np.column_stack((contacts, rg))
    y = np.stack([np.r_[r["occ"], r["center"]] for r in obs])
    groups = np.array([np.r_[mask, False] for mask in masks.values()]
                      + [np.arange(x.shape[1])==x.shape[1]-1])
    baseline = np.mean([abs(a-b) for a,b in combinations(y,2)],axis=0)
    benchmark = np.array([baseline[g].mean() for g in groups])
    lo, hi, feasible = _lp(x, y, groups, benchmark)
    excluded = lo > 1+1e-6 and not feasible
    return dict(**out, lp_lower=lo, lp_upper=hi, impossible_3=int(excluded),
                feasible_3=int(feasible), impossible=int(excluded or out["impossible_rmsf"]))


def _legacy_check():
    """Replay saved Villin tests without executing any simulation or writing files."""
    from pathlib import Path
    from collections import defaultdict
    import csv
    import json

    frontier = Path(__file__).resolve().parents[1]
    archive = frontier/"generation/results"
    stock = frontier.parents[1]/"gpu/results/v1"
    ca = json.loads((stock/"system.json").read_text())["ca"]
    refs = []
    for seed in (101, 202):
        with np.load(stock/f"ns_stock_{seed}.frames.npz") as original:
            refs.append(original["x"][1:,ca])
    with (archive/"limits.csv").open() as f:
        limits = {(v["arm"],v["seed"]):v for v in csv.DictReader(f)}
    groups = defaultdict(list)
    with (archive/"trials.csv").open() as f, np.load(archive/"conformations.npz") as old:
        for row in csv.DictReader(f):
            arm, seed = row["arm"], row["seed"]
            initial, xyz, weights = (old[f"{arm}_{seed}_{suffix}"] for suffix in ("x0","xyz","weights"))
            result, contacts, residues = evaluate(initial, xyz, weights, refs)
            bounds = diagnose(initial, xyz, refs)
            assert len(contacts) == 82 and len(residues) == 35
            for current, saved, tol in ((result, row, 1e-10), (bounds, limits[arm,seed], 1e-7)):
                for key in current.keys() & saved.keys():
                    assert abs(current[key]-float(saved[key])) < tol, (arm, seed, key)
            assert result["native_hidden_mae"] <= result["native_mae"] + ATOL
            assert result["near_new_hidden_mae"] <= result["near_new_mae"] + ATOL
            groups[arm].append(result)
    fields = ("terminal_rmsf_ratio", "internal_rmsf_ratio", "native_hidden_mae", "near_new_hidden_mae")
    print("arm", "n", *fields)
    for arm, rows in groups.items():
        print(arm, len(rows), *(f"{np.mean([r[k] for r in rows]):.6f}" for k in fields))


if __name__ == "__main__":
    _legacy_check()
