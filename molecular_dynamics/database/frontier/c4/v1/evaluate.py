"""Post-freeze numerical answers and independent calibration and test launches."""

import numpy as np

from .grid import grid, grid_diagnostics
from .model import CFG, fragments, moments, process, stream
from .predict import check_freeze, cost, write_table
from .shoots import launch


def reference(labels, p):
    """First-step equations with different transient sets for q and m."""
    a, b = labels.a, labels.b
    interior = ~(a | b)
    op = np.eye(len(p)) - p
    q, m = b.astype(float), np.zeros(len(b))
    q[interior] = np.linalg.solve(op[interior][:, interior], p[interior][:, b].sum(axis=1))
    m[~b] = np.linalg.solve(op[~b][:, ~b], np.full((~b).sum(), labels.dt))
    return q, m


def residuals(labels, stats, q, m):
    """Signed mean stopped residual at each sampled origin before projection."""
    cq, cm, times = stats
    n = cm.sum(axis=1)
    i = labels.starts
    if not (n[i] > 0).all() or not np.array_equal(n, cq.sum(axis=1)):
        raise ValueError("incomplete residual panel")
    return (cq[i] @ q / n[i] - q[i], (cm[i] @ m + times[i]) / n[i] - m[i])


def check_draws(name, stage, count, out):
    labels, p, _ = process(name)
    with cost(out, "calibration" if stage == 3 else "validation", name) as used:
        hits, steps = launch(p, labels.a, labels.b, labels.starts, count, stream(name, stage))
        lag = max(CFG["check_lags"])
        paths = fragments(p, labels.starts, CFG["short_per_origin"], lag, stream(name, stage + 1))
        results = {"hits": hits, "steps": steps}
        for h in CFG["check_lags"]:
            for k, value in enumerate(moments(labels, paths[:, : h + 1])):
                results[f"h{h}_{k}"] = value
        used.update(launches=steps.size + len(paths), steps=int(steps.sum()) + lag * len(paths))
    return results


def panel(labels, data):
    q_shoot = data["hits"].mean(axis=1)
    m_shoot = data["steps"].mean(axis=1) * labels.dt
    stats = {h: [data[f"h{h}_{k}"] for k in range(3)] for h in CFG["check_lags"]}
    return q_shoot, m_shoot, stats


def state_info(labels, s):
    return dict(
        state=int(s),
        index=int(labels.index[s]),
        direction=int(labels.direction[s]),
        withheld=bool(labels.withheld[s]),
    )


def arrays(z, prefix):
    return {key[len(prefix) :]: z[key] for key in z if key.startswith(prefix)}


def navigation(name, fit, calibration):
    """Rank all origins using only calibration estimates and stopped residuals."""
    labels, _, mu = process(name)
    i = labels.starts
    qs, ms, stats = panel(labels, calibration)
    scale = mu[i] @ ms
    for method in labels.methods:
        q, m = (fit[f"{method}_{k}"].mean(axis=0) for k in ("q", "m"))
        errors = [residuals(labels, s, q, m) for s in stats.values()]
        rq, rm = np.max(np.abs(errors), axis=0)
        qe = np.abs(q[i] - qs)
        me = np.abs(m[i] - ms) / scale
        priorities = qe + me + rq + rm / scale
        for rank, j in enumerate(np.argsort(-priorities, kind="stable")[:3], 1):
            yield dict(
                system=name,
                method=method,
                rank=rank,
                **state_info(labels, i[j]),
                q_error=qe[j],
                m_error_scaled=me[j],
                q_residual=rq[j],
                m_residual_scaled=rm[j] / scale,
                priority=priorities[j],
            )


def evaluate(out):
    check_freeze(out)
    with np.load(out / "operator.npz", allow_pickle=False) as z:
        cal, shortlist = {}, []
        for name in CFG["systems"]:
            data = check_draws(name, 3, CFG["calibration_per_origin"], out)
            cal.update({f"{name}_{key}": value for key, value in data.items()})
            shortlist.extend(navigation(name, arrays(z, name + "_"), data))
    # No test paths exist when the list is written. Never retrain on these locations.
    with cost(out, "write_calibration"):
        write_table(out / "navigation.csv", shortlist)
        np.savez_compressed(out / "calibration.npz", **cal)
    test = {}
    with cost(out, "grid"):
        write_table(out / "grid.csv", list(grid_diagnostics()))
    for name in CFG["systems"]:
        data = check_draws(name, 5, CFG["test_per_origin"], out)
        labels, p, mu = process(name)
        q, m = reference(labels, p)
        if name != "persistent":
            x, v, L, _, q0, m0 = grid(name, CFG["intervals"])
            np.testing.assert_allclose([q, m], [q0, m0], rtol=1e-11, atol=1e-13)
            data.update(x=x, potential=v, generator=L)
        data.update(p=p, mu=mu, q=q, m=m)
        test.update({f"{name}_{key}": value for key, value in data.items()})
    with cost(out, "write_validation"):
        np.savez_compressed(out / "validation.npz", **test)
