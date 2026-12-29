"""Held-out Villin contact, fluctuation and compactness metrics. Evaluation only.

evaluate(x0, xyz, weights, savedir, refs=None) writes a flat JSON summary and
four CSV diagnostics. Coordinates in nm. Supplied references exclude t=0.
No target is loaded when the module is imported.
"""
import csv
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

import numpy as np


MD = Path(__file__).resolve().parents[3]
STOCK = MD / "gpu/results/v1"
CA = np.array(json.loads((STOCK / "system.json").read_text())["ca"])
BOX = np.fromstring((MD / "data/v1/warm.gro").read_text().splitlines()[-1], sep=" ")
PAIRS = np.triu_indices(len(CA), k=4)
PRIMARY = ("native_mae", "near_new_mae", "rmsf_mae_nm", "rg_mae_nm")


def _chain(frames):
    a = np.asarray(frames, dtype=np.float64)
    if a.ndim != 3 or a.shape[1:] not in ((len(CA), 3), (8867, 3)) or len(a) == 0:
        raise ValueError("Expected (frames, 35 or 8867, 3) in topology order")
    if not np.isfinite(a).all():
        raise ValueError("All coordinates must be finite")
    ca = a[:, CA] if a.shape[1] == 8867 else a
    # Minimum-image consecutive bonds, never a minimum image of a distant residue pair.
    diff = np.diff(ca, axis=1)
    diff -= BOX * np.rint(diff / BOX)
    length = np.linalg.norm(diff, axis=-1)
    if np.any((np.median(length, axis=1) < .2) | (np.median(length, axis=1) > .6)):
        raise ValueError("Check nm units and Villin C-alpha atom order")
    xyz = np.zeros_like(ca)
    xyz[:, 1:] = np.cumsum(diff, axis=1)
    return xyz - xyz.mean(axis=1, keepdims=True)


def _stock():
    for seed in (101, 202):
        with np.load(STOCK / f"ns_stock_{seed}.frames.npz") as z:
            frames = z["x"].astype(np.float64)
        with (STOCK / f"ns_stock_{seed}.csv").open() as f:
            hashes = {int(r["step"]): r["x"] for r in csv.DictReader(f)}
        if frames.shape != (21, 8867, 3) or any(
            sha256(x.tobytes()).hexdigest() != hashes[k * 25000] for k, x in enumerate(frames)
        ):
            raise ValueError(f"Reference coordinate verification failed for seed {seed}")
        yield str(seed), frames[1:]


def _distances(x):
    i, j = PAIRS
    return np.linalg.norm(x[:, i] - x[:, j], axis=-1)


def _summarize(ca, base, weights):
    # Align each frame independently to the input template, not to any held-out mean.
    left, _, right = np.linalg.svd(ca.transpose(0, 2, 1) @ base)
    left[:, :, -1] *= np.sign(np.linalg.det(left @ right))[:, None]
    aligned = ca @ (left @ right)
    mean = np.sum(weights[:, None, None] * aligned, axis=0)
    rmsf = np.sqrt(np.sum(weights[:, None] * np.sum((aligned-mean)**2, axis=2), axis=0))
    rg = np.sqrt(np.mean(np.sum(ca**2, axis=2), axis=1))
    occ = np.sum(weights[:, None] * (_distances(ca) < .8), axis=0).clip(0, 1)
    return dict(occ=occ, rmsf=rmsf, rg=rg, weight=weights, center=float(weights @ rg))


def _wasserstein(a, b):
    # Integral of the absolute difference of weighted empirical Rg CDFs.
    x = np.concatenate([a["rg"], b["rg"]])
    w = np.concatenate([a["weight"], -b["weight"]])
    order = np.argsort(x)
    return float(np.abs(w[order].cumsum()[:-1]) @ np.diff(x[order]))


def _compare(a, b, masks):
    loss = np.abs(a["occ"] - b["occ"])
    result = {}
    for group, mask in masks.items():
        result[group + "_mae"] = float(loss[mask].mean())
        result[group + "_max"] = float(loss[mask].max())
        result[group + "_global_abs"] = float(abs(a["occ"][mask].mean()-b["occ"][mask].mean()))
        result[group + "_large_fraction"] = float((loss[mask] >= .25-1e-12).mean())
    diff = np.abs(a["rmsf"]-b["rmsf"])
    result.update(rmsf_mae_nm=float(diff.mean()), rmsf_max_nm=float(diff.max()),
                  rg_mae_nm=abs(a["center"]-b["center"]), rg_w1_nm=_wasserstein(a,b))
    return result


def _write(path, rows):
    with path.open("w", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def evaluate(x0, xyz, weights, savedir, refs=None):
    """Evaluate a frozen ensemble; never use the output for reweighting or selection.

    x0 is one 8867-atom starting structure. xyz and each trajectory in refs are
    arrays (n,8867,3) or (n,35,3) in nm. At least two references are required.
    The per-frame input weights are nonnegative and normalized internally.
    References are equally weighted as runs, irrespective of their lengths.
    """
    if np.shape(x0) != (8867, 3):
        raise ValueError("x0 must be one full Villin starting configuration")
    base = _chain(np.asarray(x0)[None])[0]
    dist0 = _distances(base[None])[0]
    masks = {"native": dist0 < .8, "near_new": (dist0 >= .8) & (dist0 < .95)}
    if not all(m.any() for m in masks.values()):
        raise ValueError("Initial contact classes must be nonempty")
    ca = _chain(xyz)
    w = np.asarray(weights, dtype=float)
    if (w.shape != (len(ca),) or not np.isfinite(w).all() or (w < 0).any()
            or not np.isfinite(w.sum()) or w.sum() <= 0):
        raise ValueError("Expected one nonnegative finite weight per frame and positive total")
    w = w / w.sum()
    predicted = _summarize(ca, base, w)
    sources = _stock() if refs is None else ((str(i), x) for i, x in enumerate(refs))
    observed = {}
    for key, coords in sources:
        chain = _chain(coords)
        observed[key] = _summarize(chain, base, np.full(len(chain), 1./len(chain)))
    if len(observed) < 2:
        raise ValueError("At least two independent reference trajectories are required")

    summary = dict(frames=len(w), reference_runs=len(observed),
                   weight_effective_frames=float(1/(w@w)),
                   native_pairs=int(masks["native"].sum()), near_new_pairs=int(masks["near_new"].sum()),
                   rg_mean_nm=predicted["center"],
                   ref_rg_mean_nm=float(np.mean([s["center"] for s in observed.values()])))
    all_data = {"candidate": predicted, **observed}
    comparisons = []
    pairs = list(combinations(observed, 2))
    for prefix, group in (("", [("candidate", k) for k in observed]), ("ref_", pairs)):
        rows = []
        for i, j in group:
            scores = _compare(all_data[i], all_data[j], masks)
            comparisons.append(dict(left=i, right=j, **scores))
            rows.append(scores)
        for key in rows[0]:
            summary[prefix+key] = float(np.mean([row[key] for row in rows]))
    for key in PRIMARY:
        summary["pass_"+key] = int(summary[key] <= summary["ref_"+key]+1e-12)
    summary["pass_all"] = int(all(summary["pass_"+key] for key in PRIMARY))

    def detail(field, position):
        value = float(predicted[field][position])
        vals = {s:float(ref[field][position]) for s, ref in observed.items()}
        return dict(prediction=value, **{"ref_"+s:v for s,v in vals.items()},
                    signed_delta=value-float(np.mean(list(vals.values()))),
                    mae=float(np.mean([abs(value-v) for v in vals.values()])),
                    ref_mae=float(np.mean([abs(vals[i]-vals[j]) for i,j in pairs])))

    out = Path(savedir)
    out.mkdir(parents=True, exist_ok=True)
    contacts = [dict(scope=label, i=int(PAIRS[0][k])+1, j=int(PAIRS[1][k])+1,
                     initial_nm=float(dist0[k]), **detail("occ", k))
                for label, mask in masks.items() for k in np.flatnonzero(mask)]
    _write(out/"metrics_pairs.csv", contacts)
    _write(out/"metrics_residues.csv",
           [dict(residue=k+1, **detail("rmsf", k)) for k in range(len(CA))])
    _write(out/"metrics_refs.csv", comparisons)
    _write(out/"metrics_rg.csv", [dict(source=name, frame=k+1, weight=float(weight), rg_nm=float(rg))
          for name, run in all_data.items() for k,(weight,rg) in enumerate(zip(run["weight"],run["rg"]))])
    (out/"metrics.json").write_text(json.dumps(summary, ensure_ascii=False, indent=2,
                                               allow_nan=False, sort_keys=True)+"\n")
    return summary
