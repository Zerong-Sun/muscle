"""Offline scoring of frozen B2 C-alpha ensembles against two separate targets.

Each selected start receives equal mass, as do its five MD frames. These are
descriptive ensemble errors, not inferred equilibrium probabilities.
"""

from collections import defaultdict
from functools import cache
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path

import numpy as np

_INTERNAL = Path(__file__).resolve().parents[2] / "internal"
_spec = spec_from_file_location("_b2_internal_assess", _INTERNAL / "assess.py")
_assess = module_from_spec(_spec)
_spec.loader.exec_module(_assess)
PRIMARY = _assess.PRIMARY
_REF = tuple("ref_" + key for key in PRIMARY)
_REGION = ("terminal_rmsf_mae_nm", "internal_rmsf_mae_nm")


@cache
def _references(domain):
    """Load only during scoring, never during proposal generation or selection."""
    with np.load(_INTERNAL / "results" / "conformations.npz") as archive:
        initial = archive[domain + "_initial"]
        local = archive[domain + "_refs"]
    with np.load(_INTERNAL / "data" / (domain + ".npz")) as data:
        base, long = data["initial"], data["refs"]
    if (
        base.shape != initial.shape
        or local.shape != (2, 50, *initial.shape)
        or long.shape != (5, 400, *initial.shape)
    ):
        raise ValueError(f"Unexpected reference shapes for {domain}")
    return {"local": (initial, local), "long": (base, long)}


def score(domain, raw, placed, final):
    """Score a complete selection. Shapes are (k,n,3), (k,n,3), (k,5,n,3) in nm.

    Worst sites use maximum mean absolute error over reference runs. Indices
    start at one. Ties resolve in residue order. Contact errors are fractions.
    """
    raw, placed, final = map(np.asarray, (raw, placed, final))
    if (
        raw.ndim != 3
        or raw.shape[-1] != 3
        or len(raw) == 0
        or placed.shape != raw.shape
        or final.shape != (len(raw), 5, *raw.shape[1:])
    ):
        raise ValueError("Expected matching C-alpha ensembles and five frames per start")
    stages = {"raw": raw, "placed": placed, "md": final.reshape(-1, *raw.shape[1:])}
    rows = []
    for target, (base, refs) in _references(domain).items():
        for stage, frames in stages.items():
            metrics, pairs, residues = _assess.evaluate(base, frames, np.ones(len(frames)), refs)
            row = dict(
                target=target,
                stage=stage,
                frames=len(frames),
                **{k: metrics[k] for k in (*PRIMARY, *_REF, "pass_all", *_REGION)},
            )
            # assess.native_max averages per-reference maxima, which can occur at
            # different sites. Locate one common worst site across references.
            for scope in ("native", "near_new"):
                pair = max(
                    (p for p in pairs if p["scope"] == scope), key=lambda p: p["mae"], default=None
                )
                for field in ("i", "j", "mae"):
                    row[f"worst_{scope}_{field}"] = pair[field] if pair else None
            site = max(residues, key=lambda r: r["mae"])
            row.update(
                worst_residue=site["residue"],
                worst_rmsf_mae_nm=site["mae"],
                worst_region="terminal" if site["terminal"] else "internal",
            )
            rows.append(row)
    return rows


def summarize(rows):
    """Group final errors by system and method. Ranges describe seeds, not CIs.

    Original metric names hold means, pass_all counts successful runs. A lone
    seed has identical min and max. A duplicate seed is never extra evidence.
    """
    keys = ("domain", "pool", "policy", "target")
    groups = defaultdict(dict)
    for row in rows:
        if row["stage"] != "md":
            continue
        key = tuple(row[k] for k in keys)
        seed = int(row["seed"])
        if seed in groups[key]:
            raise ValueError(f"Duplicate MD score for {key}, seed {seed}")
        groups[key][seed] = row

    result = []
    for key, runs in sorted(groups.items()):
        values = list(runs.values())
        summary = {k: values[0][k] for k in keys}
        summary.update(stage="md", runs=len(runs), pass_all=sum(int(r["pass_all"]) for r in values))
        for metric in (*PRIMARY, *_REGION, *_REF):
            data = [float(r[metric]) for r in values if r[metric] not in ("", None)]
            if metric in _REF:
                if len(set(data)) > 1:
                    raise ValueError(f"Inconsistent {metric} for {key}")
                summary[metric] = data[0] if data else None
            else:
                summary[metric] = float(np.mean(data)) if data else None
                summary[metric + "_min"] = min(data, default=None)
                summary[metric + "_max"] = max(data, default=None)
        result.append(summary)
    return result
