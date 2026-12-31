"""Fit on two development replicas first. Score the locked weights on three replicas later."""

# ruff: noqa: E402, I001
from time import perf_counter

BEGIN = perf_counter()
import sys
import warnings
from pathlib import Path

import numpy as np
import scipy
from scipy.optimize import linprog, OptimizeWarning

import features34 as f
import certificate34 as cert


def linear(c, ab, b, **kw):
    with warnings.catch_warnings():
        warnings.filterwarnings(
            "ignore", message="Unrecognized options detected", category=OptimizeWarning
        )
        res = linprog(
            c,
            A_ub=ab,
            b_ub=b,
            method="highs-ds",
            options=dict(
                primal_feasibility_tolerance=1e-9, dual_feasibility_tolerance=1e-9, threads=1
            ),
            **kw,
        )
    if not res.success:
        raise ArithmeticError(res.message)
    return res


def minimax(counts, den, target, n):
    x = counts / den
    mu = target / (den * n)
    rows, cols = x.shape
    a = np.column_stack([np.vstack([x.T, -x.T]), -np.ones(2 * cols)])
    primal = linear(
        np.r_[np.zeros(rows), 1.0],
        a,
        np.r_[mu, -mu],
        A_eq=np.r_[np.ones(rows), 0.0][None],
        b_eq=[1.0],
    )
    # Minimize h - mu @ (u+ - u-), h >= max_i X[i,:] @ (u+ - u-).
    dual_a = np.vstack([np.column_stack([x, -x, -np.ones(rows)]), np.r_[np.ones(2 * cols), 0.0]])
    dual = linear(
        np.r_[-mu, mu, 1.0],
        dual_a,
        np.r_[np.zeros(rows), 1.0],
        bounds=[(0, None)] * (2 * cols) + [(None, None)],
    )
    u = dual.x[:cols] - dual.x[cols:-1]
    if abs(dual.fun) < 1e-10:
        u[:] = 0.0
    result = dict(w=cert.sparse(primal.x[:-1]), u=cert.sparse(u))
    proof = cert.verify(counts, den, target, n, result)
    assert abs(primal.fun + dual.fun) < 1e-7
    return dict(**result, **proof)


def panels(feature, pools, references):
    target = references.sum(0)
    n = len(references) * 400
    result = {}
    for name, (x, _) in pools.items():
        result[name] = {}
        for layer, cut in feature.cut.items():
            result[name][layer] = minimax(x[:, :cut], feature.divisor[:cut], target[:cut], n)
    return result


def run(out):
    out.mkdir(parents=True, exist_ok=False)
    f.digests(f.HERE / "protocol.sha256")
    f.digests(f.HERE / "sources.sha256")
    domain_data = {}
    for dm in f.DOMAINS:
        h = f.Features(dm)
        p = h.pools()
        train = h.references(0, 2)
        domain_data[dm] = (h, p)
        folder = out / dm
        folder.mkdir()
        f.write(folder / "features.json", h.metadata())
        f.write(folder / "rows.json", {key: v[1] for key, v in p.items()})
        f.write(folder / "development.json", panels(h, p, train))
    frozen = {dm: f.ref.sha(out / dm / "development.json") for dm in f.DOMAINS}
    f.write(out / "locked.json", frozen)
    mark = perf_counter()
    for dm, (h, p) in domain_data.items():
        assert f.ref.sha(out / dm / "development.json") == frozen[dm]
        hold = h.references(2, 5)
        f.write(out / dm / "oracle.json", panels(h, p, hold))
    end = perf_counter()
    f.write(
        out / "timing.json",
        dict(
            development_s=mark - BEGIN,
            oracle_s=end - mark,
            total_s=end - BEGIN,
            numpy=np.__version__,
            scipy=scipy.__version__,
            python=sys.version,
            protocol=f.ref.sha(f.HERE / "protocol.sha256"),
            sources=f.ref.sha(f.HERE / "sources.sha256"),
        ),
    )


if __name__ == "__main__":
    run(Path(sys.argv[1]))
