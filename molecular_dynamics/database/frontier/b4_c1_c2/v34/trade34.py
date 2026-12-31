"""A posteriori lower bound on transfer under a fixed development-error budget."""

import sys
from fractions import Fraction
from pathlib import Path
from time import perf_counter

import certificate34 as c
import features34 as f
import numpy as np
import ties34 as ties


def multipliers(data):
    from solve34 import linear

    counts, den, train, held, best = data
    x = counts / den
    n, k = x.shape
    a = train / (800 * den)
    b = held / (1200 * den)
    budget = float(best + ties.TOL)
    matrix = np.vstack(
        [np.column_stack([x, -x, x, -x, -np.ones(n)]), np.r_[np.zeros(2 * k), np.ones(2 * k), 0.0]]
    )
    lp = linear(
        np.r_[budget - a, budget + a, -b, b, 1.0],
        matrix,
        np.r_[np.zeros(n), 1.0],
        bounds=[(0.0, None)] * (4 * k) + [(None, None)],
    )
    vp, vn, up, un = np.split(lp.x[:-1], 4)
    return dict(v=c.sparse(vp - vn), u=c.sparse(up - un))


def exact(data, evidence):
    x, den, dev, held, best = data
    v, u = [dict(evidence[tag]) for tag in ("v", "u")]
    if not all(
        type(i) is int and 0 <= i < len(den) and type(val) is int
        for table in [v, u]
        for i, val in table.items()
    ):
        raise ValueError("invalid certificate index or coefficient")
    d = sum(map(abs, v.values()))
    scale = max(c.SCALE, sum(map(abs, u.values())))

    def dot(row, weights):
        return sum(
            (Fraction(int(row[i]) * val, int(den[i])) for i, val in weights.items()), Fraction(0)
        )

    support = max(dot(row, v) + dot(row, u) for row in x)
    bound = (dot(dev, v) / 800 + dot(held, u) / 1200 - d * (best + ties.TOL) - support) / scale
    return dict(lower=str(bound), value=float(bound), budget=str(best + ties.TOL))


def run(folder, out):
    begin = perf_counter()
    result = {}
    for domain in f.DOMAINS:
        data = ties.matrix(domain, folder)
        evidence = multipliers(data)
        proof = exact(data, evidence)
        assert (
            proof["value"]
            <= f.read(folder / "ties.json")["results"][domain]["errors"]["close"]["error"]
        )
        result[domain] = dict(proof=proof, evidence=evidence)
        print(domain, proof)
    f.write(out, dict(results=result, total_s=perf_counter() - begin))


if __name__ == "__main__":
    run(Path(sys.argv[1]), Path(sys.argv[2]))
