"""Screen cheaper direct Ewald factors, holding the archived V2 energy fixed."""
import argparse
import csv
import json
import math
from pathlib import Path
import sys

import numpy as np
from numpy.polynomial import Chebyshev, Polynomial

ALPHA = float(np.float32(3.12341327434))
TABLE = Path(__file__).resolve().parents[2] / "src/coefficients.json"


def reference(r):
    x = ALPHA*r
    return np.array(list(map(math.erfc, x))) + (2/math.sqrt(math.pi))*x*np.exp(-x*x)


def unpack(data, name, split):
    c, k, *terms = (float.fromhex(t[:-1]) for t in data[name])
    co = np.empty(len(terms))
    co[::2], co[1::2] = terms[:split][::-1], terms[split:][::-1]
    return c, k, Polynomial(co)


def fit(degree, k, c, lo=0.):
    # t=r+k*r^2 is strictly increasing on [0, 1] for the scanned k.
    k = float(np.float32(k))
    def target(t):
        return np.sqrt(reference(2*t/(1+np.sqrt(1+4*k*t))))
    curve = Chebyshev.interpolate(target, degree, domain=[lo+k*lo*lo, 1+k])
    coefficients = curve.convert(kind=Polynomial, domain=[c-1, c+1]).coef
    return c, k, Polynomial(coefficients.astype("f").astype(float))


def grid(n, energy):
    r = (np.arange(n)+0.5)/n
    c, k, p = energy
    z = r-c+k*r*r
    u = p(z)
    derived = u*u - 2*r*u*p.deriv()(z)*(1+2*k*r)
    return r, reference(r), derived


def score(candidate, points):
    c, k, p = candidate
    r, true, derived = points
    value = p(r-c+k*r*r)**2
    delta = value-true
    mismatch = value-derived
    return np.sqrt(np.mean(delta**2)), np.max(np.abs(delta)), np.sqrt(np.mean(mismatch**2))


def rounded(candidate, r, exact):
    """Approximate binary32 FMA by FP64 multiply-add followed by rounding."""
    c, k, p = candidate
    def single(a):
        return a.astype("f").astype(float)
    z = single(k*single(r*r) + single(r-c))
    z2 = single(z*z)
    def chain(co):
        v = co[-1]
        for a in co[-2::-1]:
            v = single(v*z2+a)
        return v
    value = single(chain(p.coef[1::2])*z + chain(p.coef[::2]))
    diff = single(value*value)-exact
    return np.sqrt(np.mean(diff**2)), np.max(np.abs(diff))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, help="create a new CSV without overwriting")
    args = parser.parse_args()
    data = json.loads(TABLE.read_text())
    base = unpack(data, "dual_scale", 6)
    energy = unpack(data, "hybrid_potential", 7)
    train = grid(4096, energy)
    test = grid(131072, energy)
    assert np.array_equal(fit(11, base[1], base[0])[2].coef, base[2].coef)
    limit = score(base, train)
    rows = []
    def record(name, candidate, points=test):
        c, k, p = candidate
        metrics = score(candidate, points) + rounded(candidate, points[0], points[1])
        rows.append([name, p.degree(), c, f"{k:.9g}", *(f"{x:.9g}" for x in metrics)])
    record("V2", base)
    for degree in (8, 9, 10, 11):
        candidates = (fit(degree, i/1000, base[0]) for i in range(-490, 1))
        best = min(candidates, key=lambda v: max(x/y for x,y in zip(score(v, train), limit)))
        record("scan", best)
    _, true, derived = test
    diff = derived-true
    rows.append(["energy_derivative", "", "", "", f"{np.sqrt(np.mean(diff**2)):.9g}",
                f"{np.max(np.abs(diff)):.9g}", "0", "", ""])
    far = tuple(a[a.size//2:] for a in test)
    record("far_V2", base, far)
    for degree in (5, 6, 7, 8, 9):
        record("far_plain", fit(degree, 0., 0.75, 0.5), far)
    def report(f):
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(["case", "degree", "center", "k", "rms_S", "max_abs_S", "rms_consistency",
                         "rounded_rms_S", "rounded_max_abs_S"])
        writer.writerows(rows)
    report(sys.stdout)
    if args.out:
        with args.out.open("x") as f:
            report(f)


if __name__ == "__main__":
    main()
