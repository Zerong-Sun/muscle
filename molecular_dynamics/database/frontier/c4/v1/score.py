"""Read frozen predictions and validation panels. No calls to a sampler or a fitter."""

import numpy as np

from .evaluate import arrays, panel, residuals, state_info
from .model import CFG, Labels, stream
from .predict import check_freeze, write_table


def log_error(a, b):
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(a > 0, np.abs(np.log(a / b)), np.inf)


def loss(labels, q, m, ref):
    i = labels.starts
    qe = np.abs(q[:, i] - ref["q"][i])
    me = log_error(m[:, i], ref["m"][i])
    start = m @ ref["mu"]
    metrics = np.column_stack((qe.max(1), me.max(1), log_error(start, ref["m"] @ ref["mu"])))
    return metrics, qe, me, start


def bootstrap(system, method, errors, base, weights, reasons):
    """One simultaneous family per predeclared model and process."""
    values = np.column_stack((errors, errors - base))
    for j, vec in enumerate(values.T):
        key = list(CFG["primary"])[j % 3]
        kind = "primary" if j < 3 else "delta_vs_bins"
        limit = CFG[kind][key]
        if np.isfinite(vec).all():
            boot = weights @ vec
            lo, hi, upper = np.quantile(boot, [0.025, 0.975, 1 - 0.05 / 6])
        else:
            lo, hi, upper = None, None, float("inf")
        if not upper <= limit:
            reasons.append(f"{kind}_{key}")
        yield dict(
            system=system,
            method=method,
            kind=kind,
            metric=key,
            mean=vec.mean(),
            low95=lo,
            high95=hi,
            simultaneous_upper=upper,
            limit=limit,
            passed=bool(upper <= limit),
        )


def algebra(fit, task):
    product = np.einsum("rij,rj->ri", fit[f"{task}_op"], fit[f"{task}_coef"])
    return np.abs(product - fit[f"{task}_rhs"]).max(axis=1)


def summarize(name, models, ref, tables):
    labels = Labels(models["index"], models["direction"], float(models["dt"]))
    i = labels.starts
    mu = ref["mu"]
    scale = mu @ ref["m"]
    qs, ms, stats = panel(labels, ref)
    sq = float(np.max(np.abs(qs - ref["q"][i])))
    sm = float(np.max(log_error(ms, ref["m"][i])))
    n = CFG["fit_seeds"]
    weights = stream(name, 7).multinomial(n, np.full(n, 1 / n), size=CFG["bootstrap_draws"]) / n
    baseline = loss(labels, models["bins_q"], models["bins_m"], ref)[0]
    if "gap_removed" in models:
        for r, removed in enumerate(models["gap_removed"]):
            tables["gaps"].append(
                dict(
                    system=name,
                    repeat=r,
                    missing_edge="11->12",
                    fragments_removed=removed,
                    decision="no_route",
                )
            )
    for method in (*labels.methods, "shuffle"):
        common = dict(system=name, method=method)
        fit = arrays(models, method + "_")
        q, m = fit["q"].mean(axis=0), fit["m"].mean(axis=0)
        rq_max, rm_max = 0.0, 0.0
        for h, sample in stats.items():
            rq, rm = residuals(labels, sample, q, m)
            rq_max = max(rq_max, np.max(np.abs(rq)))
            rm_max = max(rm_max, np.max(np.abs(rm)) / scale)
            for j, s in enumerate(i):
                tables["residuals"].append(
                    dict(
                        **common,
                        **state_info(labels, s),
                        lag=h,
                        q_residual=rq[j],
                        m_residual=rm[j],
                        m_scaled_residual=rm[j] / scale,
                    )
                )
        checks = dict(
            q_residual=rq_max,
            m_scaled_residual=rm_max,
            q_shoot=np.max(np.abs(q[i] - qs)),
            m_shoot_log=np.max(log_error(m[i], ms)),
        )
        reasons = [k for k, v in checks.items() if not v <= CFG["veto"][k]]
        if method == "shuffle":
            tables["shuffle"].append(dict(**common, **checks, rejected=bool(reasons)))
            continue
        if sq > CFG["reference_limits"]["q_abs"] or sm > CFG["reference_limits"]["m_log"]:
            reasons.append("uncertain_reference")
        if not fit["valid"].all():
            reasons.append("invalid_prediction")
        errors, qe, me, start = loss(labels, fit["q"], fit["m"], ref)
        arq, arm = algebra(fit, "q"), algebra(fit, "m")
        hold = labels.withheld[i]
        for r in range(n):
            tables["seeds"].append(
                dict(
                    **common,
                    repeat=r,
                    valid=fit["valid"][r],
                    train_q_residual=arq[r],
                    train_m_residual=arm[r],
                    q_fit_origins=qe[r, ~hold].max(),
                    q_withheld=qe[r, hold].max(),
                    m_fit_origins_log=me[r, ~hold].max(),
                    m_withheld_log=me[r, hold].max(),
                    mean_time=start[r],
                    **dict(zip(CFG["primary"], errors[r], strict=True)),
                )
            )
        tables["intervals"].extend(bootstrap(name, method, errors, baseline, weights, reasons))
        for j, s in enumerate(i):
            tables["starts"].append(
                dict(
                    **common,
                    **state_info(labels, s),
                    mu=mu[s],
                    q=q[s],
                    q_exact=ref["q"][s],
                    q_shoot=qs[j],
                    m=m[s],
                    m_exact=ref["m"][s],
                    m_shoot=ms[j],
                    q_abs=abs(q[s] - qs[j]),
                    m_abs_log=log_error(m[s], ms[j]),
                )
            )
        lower, upper = np.quantile(weights @ start, [0.025, 0.975])
        tables["validation"].append(
            dict(
                **common,
                valid_seeds=fit["valid"].sum(),
                unit="tick" if name == "persistent" else "model_time",
                dt=labels.dt,
                start_exact=scale,
                start_shoot=mu[i] @ ms,
                start_predicted=start.mean(),
                start_low95=lower,
                start_high95=upper,
                q_reference_error=sq,
                m_reference_log=sm,
                **dict(zip(CFG["primary"], errors.mean(0), strict=True)),
                **checks,
                decision="navigate_only" if reasons else "pass",
                failures="|".join(reasons),
            )
        )


def score(out, dest):
    check_freeze(out)
    tables = {
        k: []
        for k in ("validation", "seeds", "starts", "residuals", "intervals", "gaps", "shuffle")
    }
    with (
        np.load(out / "operator.npz", allow_pickle=False) as op,
        np.load(out / "validation.npz", allow_pickle=False) as ref,
    ):
        for name in CFG["systems"]:
            summarize(name, arrays(op, name + "_"), arrays(ref, name + "_"), tables)
    for key, rows in tables.items():
        write_table(dest / f"{key}.csv", rows)
