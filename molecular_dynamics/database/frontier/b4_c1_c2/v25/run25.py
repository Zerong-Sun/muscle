"""Rebuild public development models, then evaluate disjoint replicas (CPU only)."""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import platform
from pathlib import Path
from time import perf_counter

import numpy as np

if __package__:
    from . import events25 as e
else:
    import events25 as e


def dump(path, record):
    path.write_text(json.dumps(record, indent=2, allow_nan=False) + "\n")


def save(path, rows):
    with path.open("x", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def score(p, y):
    out = {"joint": float(np.square(p[:13] - y[:13]).sum())}
    for i, h in enumerate((25, 50, 100)):
        out[f"first{h}"] = float((p[: 4 * (i + 1)].sum() - y[: 4 * (i + 1)].sum()) ** 2)
    out.update(
        endpoint=float((p[13] - y[13]) ** 2),
        returns=float((p[14] - y[14]) ** 2),
        count_mse=float((p[15] - y[15]) ** 2),
    )
    return out


def diagnostic(method, kernel, deletions, record):
    query = {k: record[k] for k in ("state", "d", "observed", "unknown")}
    truth = e.vector(record["state"], record["jumps"])
    p = kernel.forecast(query, method)
    alternate = [k.forecast(query, method) for k in deletions]
    ablation = abs(alternate[0][12] - alternate[1][12])
    meta = {k: record[k] for k in ("replica", "start", "state", "unknown", "observed")}
    return dict(
        **meta,
        method=method,
        observed_class=int(np.argmax(truth[:13])),
        first_time=record["start"] + record["jumps"][0][0] if record["jumps"] else None,
        count=len(record["jumps"]),
        open_end=int(truth[13]),
        p_switch=1 - p[12],
        p_end_open=p[13],
        p_return=p[14],
        expected_events=p[15],
        library_mass=kernel.mixture(query, method)[0],
        train_delete_gap=ablation,
        **{f"p{i}": v for i, v in enumerate(p[:13])},
        **score(p, truth),
    )


def summarize(rows):
    weights = np.array([1 / sum(t["replica"] == r["replica"] for t in rows) for r in rows])
    weights /= weights.sum()
    prediction = np.array([r["p_switch"] for r in rows])
    actual = np.array([bool(r["count"]) for r in rows], int)
    identifiers = {(r["replica"], r["first_time"]) for r in rows if r["count"]}
    bins = np.minimum(4, (5 * prediction).astype(int))
    calib = []
    for i in range(5):
        mask = bins == i
        mass = float(weights[mask].sum())
        fitted, frequency = (
            float(weights[mask] @ v[mask] / mass) if mass else None for v in (prediction, actual)
        )
        calib.append(
            dict(bin=i, starts=int(mask.sum()), mass=mass, forecast=fitted, frequency=frequency)
        )
    scores = dict(
        starts=len(rows),
        replicas=len({r["replica"] for r in rows}),
        closed=sum(r["state"] == -1 for r in rows),
        switches=int(actual.sum()),
        different_events=len(identifiers),
        roundtrips=sum(r["count"] >= 2 for r in rows),
        prediction=weights @ prediction,
        observed_rate=weights @ actual,
        gap=abs(weights @ (prediction - actual)),
        ece=sum(c["mass"] * abs(c["frequency"] - c["forecast"]) for c in calib if c["mass"]),
        **{
            k: weights @ np.array([r[k] for r in rows])
            for k in (
                "joint",
                "first25",
                "first50",
                "first100",
                "endpoint",
                "returns",
                "count_mse",
                "train_delete_gap",
            )
        },
    )
    return scores, calib


def grouping(domain, mode, rows, tables):
    aggregate = {}
    by_rep = {}
    for method in e.METHODS:
        keys = dict(domain=domain, mode=mode, method=method)
        cohort = [r for r in rows if r["method"] == method]
        if not cohort:
            continue
        for rep in (2, 3, 4):
            subset = [r for r in cohort if r["replica"] == rep]
            if subset:
                metrics, _ = summarize(subset)
                by_rep[method, rep] = metrics
                tables["replica"].append(dict(**keys, replica=rep, **metrics))
        for name, subset in (
            ("all", cohort),
            ("initial", [r for r in cohort if r["unknown"]]),
            ("observed_entry", [r for r in cohort if not r["unknown"]]),
        ):
            if subset:
                metrics, calibration = summarize(subset)
                tables["scores"].append(dict(**keys, cohort=name, **metrics))
                if name == "all":
                    aggregate[method] = metrics
                    tables["calibration"].extend(dict(**keys, **c) for c in calibration)
    for metric in ("joint", "first100", "endpoint", "returns"):
        differences = [
            by_rep["context", r][metric] - by_rep["constant", r][metric]
            for r in (2, 3, 4)
            if ("context", r) in by_rep
        ]
        if not differences:
            continue
        limit = 2 if metric == "joint" else 1
        # One sided Hoeffding radius for differences in [-limit,limit].
        bound = min(
            limit,
            float(np.mean(differences)) + 2 * limit * np.sqrt(np.log(20) / (2 * len(differences))),
        )
        tables["gates"].append(
            dict(
                domain=domain,
                mode=mode,
                metric=metric,
                replicas=len(differences),
                mean_delta=np.mean(differences),
                max_delta=max(differences),
                upper95_if_independent=bound,
                absolute_calibration_gap=aggregate["context"]["gap"],
                pilot_pass=(
                    len(differences) == 3
                    and max(differences) <= 0.01
                    and aggregate["context"]["gap"] <= 0.05
                ),
                authorized=False,
            )
        )


def synthetic(n=30000):
    """Test both the snippet and constant-hazard routes with a known finite mixture."""
    model = dict(
        rates={
            str(s): dict(hazard=0.02 if s == 1 else 0.04, channel=[0.1, 0.1, 0.2, 0.6])
            for s in (1, -1)
        },
        library=[],
    )
    for i, jumps in enumerate(([], [[4, 1], [10, 3]], [[34, 2]], [[91, 0]])):
        model["library"].append(
            dict(state=1, replica=i % 2, d=[0.9] * 3, unknown=True, observed=i, jumps=jumps)
        )
    kernel = e.Kernel(model)
    query = dict(state=1, d=[0.9] * 3, unknown=True, observed=2)
    rng = np.random.default_rng(e.SEED)
    rows = []
    for method in ("constant", "context"):
        p = kernel.forecast(query, method)
        sample = kernel.sampler(query, method)
        freq = np.zeros(16)
        for _ in range(n):
            freq += e.vector(1, sample(rng))
        freq /= n
        for i in range(16):
            rows.append(
                dict(
                    method=method,
                    index=i,
                    n=n,
                    forecast=p[i],
                    empirical=freq[i],
                    absolute_error=abs(freq[i] - p[i]),
                )
            )
    return rows


def run(out):
    start = perf_counter()
    for file in ("protocol.sha256", "history.sha256"):
        sha, name = (e.HERE / file).read_text().split()
        if hashlib.sha256((e.HERE / name).read_bytes()).hexdigest() != sha:
            raise ValueError("specification changed")
    out.mkdir(parents=True, exist_ok=False)
    tables = {
        k: []
        for k in (
            "tasks",
            "episodes",
            "predictions",
            "scores",
            "replica",
            "calibration",
            "gates",
            "timing",
        )
    }
    for path, _ in e.sources():
        domain = path.stem
        t = perf_counter()
        refs = e.load_refs(domain)
        read = perf_counter()
        pairs = e.choose(domain, refs[:2])
        chosen = perf_counter()
        for mode in ("core", "history"):
            base = dict(domain=domain, mode=mode)
            first = perf_counter()
            model = e.fit(domain, refs[:2], pairs, mode=mode)
            kernel = e.Kernel(model)
            fitted = perf_counter()
            path = out / (f"{domain}.json" if mode == "core" else f"{domain}_history.json")
            dump(path, model)
            ablation = [
                e.Kernel(e.fit(domain, refs[k : k + 1], pairs, replicas=(k,), mode=mode))
                for k in range(2)
            ]
            starts = []
            for replica, x in enumerate(refs):
                episodes, windows = e.trajectory(e.distances(x, pairs), replica, mode)
                if mode == "core":
                    tables["episodes"].extend(dict(domain=domain, **r) for r in episodes)
                if replica >= 2:
                    starts.extend(windows)
                tables["tasks"].append(
                    dict(
                        **base,
                        replica=replica,
                        pairs=json.dumps(pairs),
                        events=sum(r["event"] for r in episodes),
                        known_events=sum(r["event"] and not r["unknown"] for r in episodes),
                        ties=sum(r["mark"] == 3 for r in episodes),
                        starts=len(windows),
                        closed_starts=sum(r["state"] == -1 for r in windows),
                        initial=sum(r["unknown"] for r in windows),
                    )
                )
            scored = [
                diagnostic(method, kernel, ablation, w) for w in starts for method in e.METHODS
            ]
            tables["predictions"].extend(dict(**base, **r) for r in scored)
            grouping(domain, mode, scored, tables)
            validated = perf_counter()
            if not starts:
                raise ValueError("no observable landmarks to benchmark")
            rng = np.random.default_rng(e.SEED)
            samplers = [kernel.sampler(r) for r in starts]
            draws = [samplers[i % len(samplers)](rng) for i in range(10000)]
            drawn = perf_counter()
            tables["timing"].append(
                dict(
                    **base,
                    read_s=read - t if mode == "core" else 0.0,
                    select_s=chosen - read if mode == "core" else 0.0,
                    fit_s=fitted - first,
                    validation_and_model_write_s=validated - fitted,
                    sample_10000_s=drawn - validated,
                    sampled_switches=sum(map(len, draws)),
                )
            )
    synthetic_begin = perf_counter()
    tables["synthetic"] = synthetic()
    err = max(r["absolute_error"] for r in tables["synthetic"] if r["index"] < 15)
    if err >= 0.02:
        raise ValueError("synthetic check failed")
    synthetic_end = perf_counter()
    for name, rows in tables.items():
        save(out / (name + ".csv"), rows)
    info = dict(
        python=platform.python_version(),
        numpy=np.__version__,
        seed=e.SEED,
        physical_time_authorized=False,
        synthetic_max_probability_error=err,
        synthetic_seconds=synthetic_end - synthetic_begin,
        total_seconds_excluding_final_metadata=perf_counter() - start,
    )
    dump(out / "summary.json", info)
    print(json.dumps(info, indent=2))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, required=True)
    run(p.parse_args().out)
