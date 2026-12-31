"""Exhibit two near-equivalent development fits. Neither is a prediction."""

import sys
from fractions import Fraction
from pathlib import Path
from time import perf_counter

import certificate34 as c
import features34 as f
import numpy as np

TOL = Fraction(1, 10**9)


def matrix(d, folder):
    h = f.Features(d)
    k = h.cut[f.MAIN]
    values = h.pools()[f.PRIMARY][0][:, :k]
    dev = h.references(0, 2).sum(0)[:k]
    test = h.references(2, 5).sum(0)[:k]
    sol = f.read(folder / d / "development.json")[f.PRIMARY][f.MAIN]
    return values, h.divisor[:k], dev, test, Fraction(sol["primal"])


def witness(data):
    from solve34 import linear

    counts, den, train, held, best = data
    m = train / (800 * den)
    y = held / (1200 * den)
    x = counts / den
    a = np.vstack([x.T, -x.T])
    b = np.r_[m, -m] + float(best + TOL / 4)
    n = len(x)
    norm = dict(A_eq=np.ones((1, n)), b_eq=[1.0])
    primal = linear(
        np.r_[np.zeros(n), 1.0],
        np.column_stack([np.vstack([a, a]), np.repeat([0.0, -1.0], len(a))]),
        np.r_[b, y, -y],
        A_eq=np.r_[np.ones(n), 0.0][None],
        b_eq=[1.0],
    )
    trials = [linear(row, a, b, **norm).x for row in a]
    wide = max(trials, key=lambda w: max(abs(w @ x - y)))
    return dict(close=c.sparse(primal.x[:-1]), far=c.sparse(wide))


def check(data, probes):
    x, den, train, held, best = data
    out = {}
    for name, coeffs in probes.items():
        w = c.vector(coeffs, len(x))
        dev = c.upper(x, den, train, 800, w)[0]
        assert abs(dev - best) <= TOL
        test = c.upper(x, den, held, 1200, w)[0]
        out[name] = dict(dev=str(dev), transfer=str(test), error=float(test))
    return out


def run(folder, out):
    begin = perf_counter()
    summary = {}
    for d in f.DOMAINS:
        data = matrix(d, folder)
        probes = witness(data)
        summary[d] = dict(witnesses=probes, errors=check(data, probes))
        print(d, {k: v["error"] for k, v in summary[d]["errors"].items()})
    f.write(out, dict(results=summary, elapsed_s=perf_counter() - begin))


if __name__ == "__main__":
    run(Path(sys.argv[1]), Path(sys.argv[2]))
