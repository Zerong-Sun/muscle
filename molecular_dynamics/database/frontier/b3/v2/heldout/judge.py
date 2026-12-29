"""Independent C-alpha endpoint comparison. Never import this during search."""

from functools import lru_cache
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent


def squared_errors(frames, reference):
    """Optimal proper rigid alignment. Remove 3 residues at each end before fitting."""
    x = frames[:, 3:-3]
    y = reference[3:-3]
    x = x - x.mean(axis=1, keepdims=True)
    y = y - y.mean(axis=0)
    u, _, vt = np.linalg.svd(x.transpose(0, 2, 1) @ y)
    u[:, :, -1] *= np.sign(np.linalg.det(u @ vt))[:, None]
    return np.sum(np.square(x @ (u @ vt) - y), axis=2)


@lru_cache(maxsize=5)
def _references(case_id):
    if case_id not in ("t01", "t02", "t03", "t04", "t05", "t06", "t07", "t08", "t09", "t10"):
        raise ValueError("unknown case")
    a = np.load(HERE / "public" / f"{case_id}.npy", allow_pickle=False)
    b = np.load(HERE / "sealed" / f"{case_id}.npy", allow_pickle=False)
    delta = np.sqrt(squared_errors(a[None], b)[0])
    moving = delta >= 0.15
    separation = np.sqrt(np.mean(delta**2))
    if separation >= 0.09 and moving.sum() >= 4:
        label = "positive"
    elif separation <= 0.03 and delta.max() < 0.10:
        label = "control"
    else:
        label = "unknown"
    return a, b, delta, moving, label


def judge(case_id, structures_nm):
    """Return label, matches, interior RMSD to hidden structure (nm).

    True is a target match on positives and a near-start result on controls.
    Evaluate retention and structural validity separately. No state claims.
    """
    a, b, delta, moving, label = _references(case_id)
    x = np.asarray(structures_nm, dtype=np.float64)
    if x.ndim != 3 or x.shape[1:] != a.shape or not np.isfinite(x).all():
        raise ValueError(f"expected finite [batch, {len(a)}, 3] nm")
    residual = squared_errors(x, b)
    error = np.sqrt(residual.mean(axis=1))
    if label == "positive":
        near = error <= 0.14
        closer = residual.mean(axis=1) < squared_errors(x, a).mean(axis=1)
        local = residual[:, moving].mean(axis=1) <= 0.60**2 * np.mean(delta[moving] ** 2)
        match = near & closer & local
    elif label == "control":
        match = error <= 0.10
    else:
        match = np.zeros(len(x), dtype=bool)
    return label, match, error
