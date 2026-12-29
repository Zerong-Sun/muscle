"""A3 forward operators. Equal contrast Gaussian beads, all lengths in nm."""

import numpy as np
from scipy.optimize import brentq, linprog
from scipy.spatial.distance import pdist

BEADS = 32
FRAMES = 256
SEEDS = (3021, 3022, 3023, 3024)
R0 = 5.0
PRIOR_RG = 3.0
TAIL_NM = 2.0
BANDS = (0.05, 0.02)
Q = np.array([0.0, 0.01, 0.1, 0.25, 0.5, 1.0])


def probability(w, n):
    w = np.asarray(w, float)
    if w.shape != (n,) or np.any(w < 0) or not np.isclose(w.sum(), 1, atol=1e-9, rtol=0):
        raise ValueError("Expected normalized nonnegative weights")
    return w


def fret(r, r0=R0):
    """Static-distance transfer kernel, applied before averaging."""
    r = np.asarray(r, float)
    if not np.isfinite(r0) or r0 <= 0 or not np.isfinite(r).all() or np.any(r < 0):
        raise ValueError("Invalid dye distance or scale")
    return 1 / (1 + (r / r0) ** 6)


def geometry(x):
    if x.ndim != 3 or x.shape[-1] != 3 or x.shape[1] < 2 or not np.isfinite(x).all():
        raise ValueError("Expected finite [frame, bead, 3] array")
    rg2 = np.sum((x - x.mean(axis=1, keepdims=True)) ** 2, axis=2).mean(axis=1)
    return rg2, np.linalg.norm(x[:, -1] - x[:, 0], axis=1)


def debye(x, q=Q):
    """Per-frame normalized Debye intensity, including self terms."""
    geometry(x)
    q = np.asarray(q, float)
    if q.ndim != 1 or not np.isfinite(q).all() or np.any(q < 0):
        raise ValueError("Expected nonnegative q, inverse nm")
    n = x.shape[1]
    d = np.stack([pdist(frame) for frame in x])
    return np.stack([(n + 2 * np.sinc(d * qi / np.pi).sum(axis=1)) / n**2 for qi in q], axis=1)


def histogram(r, w):
    """1 nm bins and a final overflow bin. Values are masses, not densities."""
    w = probability(w, len(r))
    return np.histogram(r, bins=[*range(16), np.inf], weights=w)[0]


def chain(seed, rg=PRIOR_RG, count=FRAMES):
    """Generate Gaussian paths in free-end Laplacian modes with E[Rg²] = rg²."""
    if not np.isfinite(rg) or rg <= 0:
        raise ValueError("Nonpositive radius")
    k = np.arange(1, BEADS)
    eigen = 4 * np.sin(np.pi * k / (2 * BEADS)) ** 2
    precision = eigen * ((3 / eigen).sum() / (BEADS * PRIOR_RG**2))

    def residual(shift):
        return np.sum(3 / (precision + shift)) / BEADS - rg**2

    alpha = brentq(residual, -0.99999999 * precision.min(), 10 + 3 / rg**2)
    basis = np.cos(np.pi / BEADS * np.outer(np.arange(BEADS) + 0.5, k)) * np.sqrt(2 / BEADS)
    noise = np.random.default_rng(seed).standard_normal((count, BEADS - 1, 3))
    return basis @ (noise / np.sqrt(precision + alpha)[:, None])


def minimum_kl(rg2, target):
    """I-projection of uniform mass onto the exact second-moment constraint."""
    x = np.asarray(rg2, float)
    if x.ndim != 1 or not np.isfinite(x).all() or np.any(x < 0) or not np.isfinite(target):
        raise ValueError("Bad moments")
    if not 0 < target or not x.min() <= target**2 <= x.max():
        raise ValueError("Target lies outside finite support")
    delta = x - target**2
    if delta.min() == 0 or delta.max() == 0:
        return (delta == 0) / np.count_nonzero(delta == 0)

    def weights(tilt):
        z = delta * tilt
        w = np.exp(z - z.max())
        return w / w.sum()

    limit = 1.0
    while weights(-limit) @ delta > 0 or weights(limit) @ delta < 0:
        limit *= 2
    return weights(brentq(lambda t: weights(t) @ delta, -limit, limit))


def bounds(rg2, r, target, efficiency=None, bands=BANDS, r0=R0):
    """Exact finite-support min/max mass, or None when measured bands conflict."""
    x = np.asarray(rg2, float)
    r = np.asarray(r, float)
    dr, de = bands
    if x.ndim != 1 or r.shape != x.shape or not x.size or not np.isfinite(x).all():
        raise ValueError("Misaligned support")
    if np.any(x < 0) or not np.isfinite([target, dr, de]).all() or min(dr, de) < 0 or target <= 0:
        raise ValueError("Bad interval")
    e = fret(r, r0)
    rows = [x, -x]
    upper = [(target + dr) ** 2, -(max(0, target - dr) ** 2)]
    if efficiency is not None:
        if not 0 <= efficiency <= 1:
            raise ValueError("Bad efficiency")
        rows.extend([e, -e])
        upper.extend([efficiency + de, -efficiency + de])
    tail = (r <= TAIL_NM).astype(float)
    result = []
    for sign in (1, -1):
        sol = linprog(
            sign * tail,
            A_ub=rows,
            b_ub=upper,
            A_eq=np.ones((1, len(r))),
            b_eq=[1.0],
            bounds=(0, None),
            method="highs",
        )
        if sol.status == 2:
            return None
        if not sol.success:
            raise RuntimeError(sol.message)
        w = probability(sol.x, len(r))
        if np.max(rows @ w - upper) > 1e-7:
            raise ArithmeticError("LP primal residual")
        dual = np.dot(upper, sol.ineqlin.marginals) + sol.eqlin.marginals[0]
        if abs(dual - sol.fun) > 1e-7:
            raise ArithmeticError("LP duality gap")
        result.append((float(tail @ w), w))
    return result
