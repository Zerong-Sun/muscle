"""One condition at a time. Only train on the specified prefix of whole replicas."""

import itertools
import math
import time

import modes
import numpy as np
import visits


def measure(q, model, settings, cfg):
    dt = settings["stride"]
    m = 1 + math.ceil(settings["span"] / dt)
    core, buffer = settings["core"], settings["buffer"]
    batches = [visits.label(trace, core, buffer, m, dt) for trace in q]
    labels = np.stack([v[0] for v in batches])
    logs = [v[1] for v in batches]
    life = visits.summarize(q, labels, logs, dt)
    # Use a fixed physical lag, even if the fitted direction or output stride changes.
    rho = [modes.autocorrelation(t, cfg["evaluation_lag"] // dt) for t in q]
    mean_rho = float(np.mean(rho)) if None not in rho else None
    central = int((np.abs(q) <= 0.25).sum())
    peak = min(int((np.abs(q - sign) <= 0.25).sum()) for sign in (-1, 1))
    valley = central / peak if peak else None
    fraction = float(min((q <= -core).mean(), (q >= core).mean()))
    limits = cfg["limits"]
    reasons = []
    if model is None:
        reasons.append("no_variance")
    if mean_rho is None or mean_rho < limits["min_correlation"]:
        reasons.append("low_memory")
    if valley is None or valley > limits["max_valley"]:
        reasons.append("no_valley")
    if fraction < limits["min_core_fraction"]:
        reasons.append("rare_core")
    for state in life:
        i = state["state"]
        if state["n_exits"] < limits["min_exits"]:
            reasons.append(f"exits_{i}")
        if state["n_return_replicas"] < limits["min_return_replicas"]:
            reasons.append(f"returns_{i}")
        lower = state["ratio_low"]
        if lower is None:
            reasons.append(f"unresolved_{i}")
        elif lower <= limits["min_ratio_lower"] or state["dwell_low"] <= m * dt:
            reasons.append(f"short_{i}")
    report = dict(
        method=settings["method"],
        feature=settings["feature"],
        lag=settings["lag"],
        dt=dt,
        core=core,
        buffer=buffer,
        min_frames=m,
        mean_rho=mean_rho,
        min_rho=min(rho) if None not in rho else None,
        max_rho=max(rho) if None not in rho else None,
        valley=valley,
        min_core_fraction=fraction,
        coverage=float((labels >= 0).mean()),
        raw_crossings=int(np.count_nonzero(np.diff(q >= 0, axis=1))),
        confirmed_crossings=sum(
            sum(a["state"] != b["state"] for a, b in itertools.pairwise(trace)) for trace in logs
        ),
        passed=not reasons,
        failures="|".join(reasons),
    )
    return labels, logs, life, report


def duration(start):
    return {"wall_s": time.perf_counter() - start[0], "cpu_s": time.process_time() - start[1]}


def clock():
    return time.perf_counter(), time.process_time()


def condition(data, cfg):
    """Fit label-free candidates and apply all predeclared perturbations before deciding."""
    settings = {"primary": {}, **cfg["sensitivity"], **cfg["comparators"]}
    cache, reports, costs = {}, [], []
    rejected, unstable = [], []
    first = cfg["n_train"]
    for key, change in settings.items():
        start = clock()
        spec = cfg["primary"] | change
        feature, method = spec["feature"], spec["method"]
        dt, lag = spec["stride"], spec["lag"]
        identity = (feature, method, lag, dt)
        if identity not in cache:
            x = data[feature][:, ::dt]
            if dt <= 0 or lag % dt or cfg["evaluation_lag"] % dt:
                raise ValueError("lag must be a multiple of the save interval")
            model = modes.fit(x[:first], method, lag // dt, cfg["rank"], cfg["ridge"])
            cache[identity] = model, modes.project(x[first:], model)
        model, q = cache[identity]
        if spec.get("shuffle"):
            rng = np.random.default_rng(20261229)
            q = np.stack([rng.permutation(row) for row in q])
        labels, logs, life, report = measure(q, model, spec, cfg)
        if key == "primary":
            primary = dict(model=model, q=q, labels=labels, logs=logs, life=life)
            if not report["passed"]:
                rejected.append(key)
        iou = modes.overlap(primary["labels"][:, ::dt], labels)
        if key in cfg["sensitivity"]:
            boundary = "core" in change or "buffer" in change
            limit = "min_iou_boundary" if boundary else "min_iou_other"
            if not report["passed"]:
                rejected.append(key)
            if iou < cfg["limits"][limit]:
                unstable.append(key)
        if key == "shuffle" and report["passed"]:
            rejected.append("shuffle_passed")
        reports.append(dict(variant=key, iou=iou, **report))
        costs.append(dict(stage=key, **duration(start)))
    return primary, reports, costs, rejected, unstable
