"""Solver-independent exact rational lower and upper bounds for the minimax audit."""

from fractions import Fraction
from math import lcm

import numpy as np

SCALE = 10**12


def sparse(values):
    counts = np.rint(values * SCALE).astype(np.int64)
    return [[int(j), int(counts[j])] for j in np.flatnonzero(counts)]


def vector(record, n):
    v = np.zeros(n, dtype=np.int64)
    for j, value in record:
        if not (
            type(j) is int
            and 0 <= j < n
            and v[j] == 0
            and type(value) is int
            and 0 < abs(value) <= SCALE
        ):
            raise ValueError("invalid sparse integer vector")
        v[j] = value
    return v


def upper(x, den, target, n, w):
    mass = int(sum(map(int, w)))
    if w.min() < 0 or mass <= 0 or not np.all((0 <= x) & (x <= den)):
        raise ValueError("infeasible primal weights or invalid feature counts")
    if n * mass * int(max(den)) >= np.iinfo(np.int64).max:
        raise OverflowError("integer precision bound exceeded")
    residual = (w @ x) * n - mass * target
    # Numerators are int64-safe above. Compare denominators with Python integers.
    index = max(range(len(den)), key=lambda j: Fraction(abs(int(residual[j])), int(den[j])))
    bound = Fraction(abs(int(residual[index])), n * mass * int(den[index]))
    return bound, index


def lower(x, den, target, n, u):
    norm = sum(abs(int(v)) for v in u)
    if not norm:
        return Fraction(0), 0
    ids = np.flatnonzero(u)
    common = lcm(*(int(den[i]) for i in ids))
    # Coefficients can exceed int64 after multiplying all contact-count denominators.
    coeff = np.array([int(u[i]) * (common // int(den[i])) for i in ids], dtype=object)
    support = x[:, ids].astype(object) @ coeff
    best = int(np.argmax(support))
    mean = int(target[ids].astype(object) @ coeff)
    witness = Fraction(mean - n * int(support[best]), n * common * norm)
    return witness, best


def verify(x, den, target, n, solution):
    w = vector(solution["w"], len(x))
    u = vector(solution["u"], len(den))
    up, j = upper(x, den, target, n, w)
    lo, i = lower(x, den, target, n, u)
    gap = up - lo
    if lo < 0 or gap < 0 or gap > Fraction(1, 10**7):
        raise ValueError(f"primal or dual certificate invalid, gap {gap}")
    return dict(primal=str(up), dual=str(lo), gap=float(gap), feature=int(j), frame=i)
