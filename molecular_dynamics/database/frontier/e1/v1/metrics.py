"""C-alpha evaluator frozen from frontier/internal/assess.py (lines 5–153)."""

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
    rg = np.sqrt(np.mean(np.sum(x * x, axis=2), axis=1))
    # Chunk distance calculations; retain contact bits rather than all distances.
    contacts = np.empty((len(frames), len(i)), dtype=bool)
    chunk = max(1, 500_000 // max(1, len(i)))
    for a in range(0, len(frames), chunk):
        part = frames[a : a + chunk]
        contacts[a : a + chunk] = np.linalg.norm(part[:, i] - part[:, j], axis=2) < 0.8
    return aligned, contacts, rg


def _observables(geom, w):
    aligned, contacts, rg = geom
    mean = np.sum(w[:, None, None] * aligned, axis=0)
    rmsf = np.sqrt(np.sum(w[:, None] * np.sum((aligned - mean) ** 2, axis=2), axis=0))
    occ = np.sum(w[:, None] * contacts, axis=0).clip(0.0, 1.0)
    return dict(rmsf=rmsf, occ=occ, center=float(w @ rg), rg=rg, w=w)


def _setup(initial, frames, refs):
    base = np.asarray(initial, dtype=float)
    if base.ndim != 2 or base.shape[1] != 3 or not len(base) or not np.isfinite(base).all():
        raise ValueError("Expected finite initial C-alpha coordinates (residues, 3)")
    # Sequence separation >= 4. Retain no pairs beyond the initial cutoff.
    row, col = [], []
    for i in range(len(base) - 4):
        near = np.flatnonzero(np.linalg.norm(base[i + 4 :] - base[i], axis=-1) < 0.95)
        row.extend([i] * len(near))
        col.extend(near + i + 4)
    i, j = np.asarray(row, dtype=int), np.asarray(col, dtype=int)
    d = np.linalg.norm(base[i] - base[j], axis=-1)
    masks = {"native": d < 0.8, "near_new": d >= 0.8}
    template = base - base.mean(0)
    geom = _geometry(_coordinates(frames, base.shape), template, i, j)
    obs = []
    for ref in refs:
        arr = _coordinates(ref, base.shape)
        obs.append(_observables(_geometry(arr, template, i, j), np.full(len(arr), 1 / len(arr))))
    if len(obs) < 2:
        raise ValueError("Provide at least two independent reference trajectories, excluding t=0")
    return i, j, d, masks, geom, obs


def _w1(a, b):
    x = np.r_[a["rg"], b["rg"]]
    w = np.r_[a["w"], -b["w"]]
    order = np.argsort(x)
    return float(np.abs(w[order].cumsum()[:-1]) @ np.diff(x[order]))


def _compare(a, b, masks):
    err = np.abs(a["occ"] - b["occ"])
    row = {}
    for label, group in masks.items():
        values = err[group]
        row[label + "_mae"] = values.mean() if len(values) else None
        row[label + "_max"] = values.max() if len(values) else None
        row[label + "_large_fraction"] = (values >= 0.25 - ATOL).mean() if len(values) else None
        row[label + "_global_abs"] = (
            abs((a["occ"][group] - b["occ"][group]).mean()) if len(values) else None
        )
    diff = abs(a["rmsf"] - b["rmsf"])
    row.update(
        rmsf_mae_nm=diff.mean(),
        rmsf_max_nm=diff.max(),
        rg_mae_nm=abs(a["center"] - b["center"]),
        rg_w1_nm=_w1(a, b),
    )
    return row


def _region(label, mask, diff, pred, mean_ref):
    if not mask.any():
        return {
            label + "_rmsf_" + key: None
            for key in ("pred_nm", "ref_nm", "under_nm", "ratio", "under_fraction", "mae_nm")
        }
    value, baseline = float(pred[mask].mean()), float(mean_ref[mask].mean())
    return {
        label + "_rmsf_pred_nm": value,
        label + "_rmsf_ref_nm": baseline,
        label + "_rmsf_under_nm": baseline - value,
        label + "_rmsf_ratio": value / baseline if baseline > ATOL else None,
        label + "_rmsf_under_fraction": float((mean_ref[mask] > pred[mask] + ATOL).mean()),
        label + "_rmsf_mae_nm": float(diff[mask].mean()),
    }


def evaluate(initial, frames, weights, refs):
    """Return flat summary, per-contact records and per-residue records.

    Inputs are nm, shaped (n,3), (m,n,3), (m,), and a list of (f,n,3)
    arrays in the same residue order. All reference frames must exclude t=0.
    """
    i, j, d, masks, geom, obs = _setup(initial, frames, refs)
    w = np.asarray(weights, dtype=float)
    if (
        w.shape != (len(geom[0]),)
        or not np.isfinite(w).all()
        or (w < 0).any()
        or not np.isfinite(w.sum())
        or w.sum() <= 0
    ):
        raise ValueError("Expected one nonnegative finite weight per frame, positive sum")
    w = w / w.sum()
    pred = _observables(geom, w)
    rows = dict(
        frames=len(w),
        reference_runs=len(obs),
        weight_effective_frames=1 / float(w @ w),
        native_pairs=int(masks["native"].sum()),
        near_new_pairs=int(masks["near_new"].sum()),
        rg_mean_nm=pred["center"],
        ref_rg_mean_nm=float(np.mean([r["center"] for r in obs])),
    )
    for prefix, comparisons in (("", ((pred, r) for r in obs)), ("ref_", combinations(obs, 2))):
        vals = [_compare(a, b, masks) for a, b in comparisons]
        for key in vals[0]:
            rows[prefix + key] = (
                float(np.mean([v[key] for v in vals])) if vals[0][key] is not None else None
            )
    for key in PRIMARY:
        rows["pass_" + key] = int(rows[key] is not None and rows[key] <= rows["ref_" + key] + ATOL)
    rows["pass_all"] = int(all(rows["pass_" + key] for key in PRIMARY))

    ref_indices = list(combinations(range(len(obs)), 2))

    def detail(key, k):
        val = float(pred[key][k])
        data = np.array([r[key][k] for r in obs])
        return dict(
            prediction=val,
            **{f"ref_{u}": float(a) for u, a in enumerate(data)},
            signed_delta=val - float(data.mean()),
            mae=float(abs(data - val).mean()),
            ref_mae=float(np.mean([abs(data[u] - data[v]) for u, v in ref_indices])),
        )

    pairs, residues = [], []
    frozen = geom[1].min(0) == geom[1].max(0)
    for label, mask in masks.items():
        hidden = 0.0
        for k in np.flatnonzero(mask):
            detail_row = detail("occ", k)
            floor = detail_row["mae"] if frozen[k] else 0.0
            hidden += floor
            pairs.append(
                dict(
                    scope=label,
                    i=int(i[k] + 1),
                    j=int(j[k] + 1),
                    initial_nm=float(d[k]),
                    unanimous=int(frozen[k]),
                    hidden_mae=floor,
                    **detail_row,
                )
            )
        rows[label + "_hidden_mae"] = float(hidden / mask.sum()) if mask.any() else None
        rows[label + "_unanimous"] = int(frozen[mask].sum())
    pos = np.arange(len(pred["rmsf"]))
    end = (pos < 3) | (pos >= len(pos) - 3)
    y = np.stack([r["rmsf"] for r in obs])
    diff = abs(pred["rmsf"] - y).mean(0)
    for label, mask in (("terminal", end), ("internal", ~end)):
        rows.update(_region(label, mask, diff, pred["rmsf"], y.mean(0)))
    for k in pos:
        residues.append(dict(residue=int(k + 1), terminal=int(end[k]), **detail("rmsf", k)))
    return rows, pairs, residues
