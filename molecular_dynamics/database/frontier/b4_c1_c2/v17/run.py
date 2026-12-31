"""Generate the V17 replay tables. Run directly or as a module."""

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
    from . import semimarkov as sm
else:
    import semimarkov as sm

HORIZONS = (10, 50, 100, 200)
SEED = 2026123117


def csv_out(directory, name, rows):
    with (directory / name).open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def json_out(directory, name, data):
    (directory / name).write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")


def nll(model, r):
    """Exact arrival time and mark, or survival through the last frame."""
    if model is None:
        return (None, None) if r["event"] else (0.0, 0.0)
    q, c = sm.probabilities(model, r["state"])
    d = r["duration"]
    time = -sum(n * np.log1p(-q[i]) for i, n in sm.spans(model["starts"], 0, d - int(r["event"])))
    mark = 0.0
    if r["event"]:
        i = np.searchsorted(model["starts"], d, side="right") - 1
        time -= np.log(q[i])
        mark = -np.log(c[i, r["channel"]])
    return float(time), float(time + mark)


def metric(rows, key):
    if any(r[key] is None for r in rows):
        return None
    return (
        float(
            np.mean(
                [
                    np.mean([r[key] for r in rows if r["replica"] == rep])
                    for rep in sorted({r["replica"] for r in rows})
                ]
            )
        )
        if rows
        else None
    )


def evaluate(rows):
    probs, losses, scores, likelihoods = [], [], [], []
    for split in ("fixed", "leave_one_out"):
        folds = (
            [((0, 1), (2, 3, 4))]
            if split == "fixed"
            else [(tuple(i for i in range(5) if i != rep), (rep,)) for rep in range(5)]
        )
        for train, test in folds:
            assert set(train).isdisjoint(test)
            train_rows = [r for r in rows if r["replica"] in train]
            models = {
                "renewal": sm.fit(train_rows),
                "constant": sm.fit(train_rows, (2,)),
                "prior": sm.fit([], (2,)),
                "hold": None,
                "beta4.5": sm.fit(train_rows, beta=4.5),
                "beta499.5": sm.fit(train_rows, beta=499.5),
            }
            for name, model in models.items():
                for r in rows:
                    if r["unknown"] or r["replica"] not in test:
                        continue
                    base = dict(
                        split=split,
                        method=name,
                        train="|".join(map(str, train)),
                        replica=r["replica"],
                        start=r["start"],
                        state=r["state"],
                    )
                    time, joint = nll(model, r)
                    losses.append(
                        dict(
                            **base,
                            event=r["event"],
                            duration=r["duration"],
                            time_nll=time,
                            joint_nll=joint,
                        )
                    )
                    for h in HORIZONS:
                        # Eligibility depends on administrative end only, never outcome.
                        if r["start"] + h > 399:
                            continue
                        p = (
                            np.array([1.0, 0.0, 0.0, 0.0])
                            if model is None
                            else sm.distribution(model, r["state"], 0, h)[0]
                        )
                        actual = int(r["event"] and r["duration"] <= h)
                        channel = 1 + r["channel"] if actual else 0
                        probs.append(
                            dict(
                                **base,
                                horizon_ns=h,
                                p_hold=p[0],
                                p_25=p[1],
                                p_26=p[2],
                                p_28=p[3],
                                observed=channel,
                                brier=(1 - p[0] - actual) ** 2,
                                joint_brier=np.sum((p - np.eye(4)[channel]) ** 2),
                            )
                        )
        for name in models:
            subset = [r for r in losses if r["split"] == split and r["method"] == name]
            likelihoods.append(
                dict(
                    split=split,
                    method=name,
                    n=len(subset),
                    events=sum(r["event"] for r in subset),
                    replicas=len({r["replica"] for r in subset}),
                    time_nll=metric(subset, "time_nll"),
                    joint_nll=metric(subset, "joint_nll"),
                )
            )
            for h in HORIZONS:
                subset = [
                    r
                    for r in probs
                    if r["split"] == split and r["method"] == name and r["horizon_ns"] == h
                ]
                scores.append(
                    dict(
                        split=split,
                        method=name,
                        horizon_ns=h,
                        starts=len(subset),
                        events=sum(r["observed"] > 0 for r in subset),
                        replicas=len({r["replica"] for r in subset}),
                        brier=metric(subset, "brier"),
                        joint_brier=metric(subset, "joint_brier"),
                    )
                )
    return {
        "predictions.csv": probs,
        "losses.csv": losses,
        "scores.csv": scores,
        "likelihoods.csv": likelihoods,
    }


def synthetic(n=30000):
    """Independent, per-ns discrete simulation with administrative right censoring."""
    rng = np.random.default_rng(SEED)
    true = sm.fit([])
    truth = {}
    train = []
    for state, values in zip(
        sm.STATES, ([0.012, 0.024, 0.005, 0.014], [0.035, 0.006, 0.017, 0.003]), strict=True
    ):
        q = np.array(values)
        c = np.array([[0.1, 0.6, 0.3], [0.5, 0.3, 0.2], [0.25, 0.1, 0.65], [0.4, 0.4, 0.2]])
        true[state].update(alpha=q, beta=1 - q, gamma=c)
        # Reference clock is stepped independently of the event sampler.
        times = np.arange(2, 401)
        bins = np.digitize(times, [11, 51, 201])
        survival = np.cumprod(1 - q[bins])
        mass = np.r_[1.0, survival[:-1]] * q[bins]
        truth[state] = np.r_[survival[98], mass[:99] @ c[bins[:99]]]
        idx = np.searchsorted(1 - survival, rng.random(n))
        stop = rng.integers(50, 401, n)
        u = rng.random(n)
        for j in range(n):
            d = int(idx[j]) + 2
            end = int(stop[j])
            event = d <= end
            channel = int(np.searchsorted(c[bins[idx[j]]].cumsum(), u[j])) if event else None
            train.append(
                dict(
                    state=state,
                    replica=j,
                    unknown=False,
                    duration=min(d, end),
                    event=event,
                    channel=channel,
                )
            )
    fitted = sm.fit(train)
    rows = []
    for state in sm.STATES:
        counts = np.zeros(4)
        for _ in range(n):
            event = sm.draw_events(true, state, horizon_ns=100, rng=rng)[0]
            counts[1 + event["channel"] if event["event"] else 0] += 1
        analytic = sm.distribution(true, state, 0, 100)[0]
        approx = sm.distribution(fitted, state, 0, 100)[0]
        np.testing.assert_allclose(truth[state], analytic, rtol=0, atol=1e-13)
        for k, outcome in enumerate(("hold", "25-51", "26-51", "28-51")):
            rows.append(
                dict(
                    state=state,
                    outcome=outcome,
                    n=n,
                    truth=truth[state][k],
                    direct=counts[k] / n,
                    fitted=approx[k],
                    direct_error=abs(counts[k] / n - truth[state][k]),
                    fit_error=abs(approx[k] - truth[state][k]),
                )
            )
    return rows


def run(out):
    start = perf_counter()
    digest = hashlib.sha256((sm.HERE / "PROTOCOL.md").read_bytes()).hexdigest()
    if digest != (sm.HERE / "protocol.sha256").read_text().split()[0]:
        raise ValueError("protocol digest mismatch")
    out.mkdir(exist_ok=True, parents=True)
    if any(out.iterdir()):
        raise FileExistsError("choose an empty output directory for replay")
    refs = sm.load_refs()
    rows = [r for i, ref in enumerate(refs) for r in sm.episodes(sm.distances(ref), i)]
    parsed = perf_counter()
    model = sm.fit([r for r in rows if r["replica"] in (0, 1)])
    fitted = perf_counter()
    json_out(out, "model.json", model)
    csv_out(out, "episodes.csv", rows)
    tables = evaluate(rows)
    scenarios = []
    for state in sm.STATES:
        for age in (0, 10, 50, 200):
            for horizon in HORIZONS:
                p = sm.predict_locked(model, state, age_ns=age, horizon_ns=horizon, confirmed=True)
                for key in ("channel_prob", "channel_lower", "channel_upper"):
                    values = p.pop(key)
                    p.update(
                        {f"{key}_{pair}": v for pair, v in zip((25, 26, 28), values, strict=True)}
                    )
                scenarios.append(p)
    tables["scenarios.csv"] = scenarios
    for file, table in tables.items():
        csv_out(out, file, table)
    evaluated = perf_counter()
    rng = np.random.default_rng(SEED)
    samples = []
    for i in range(1000):
        for row in sm.draw_events(model, sm.STATES[i % 2], horizon_ns=400, rng=rng):
            samples.append(dict(sample=i, **row))
    drawn = perf_counter()
    csv_out(out, "draws.csv", samples)
    saved = perf_counter()
    synthetic_results = synthetic()
    csv_out(out, "synthetic.csv", synthetic_results)
    error = max(max(r["direct_error"], r["fit_error"]) for r in synthetic_results)
    if error >= 0.02:
        raise AssertionError("synthetic check failed")
    summary = dict(
        source_sha256=sm.SOURCE_SHA256,
        protocol_sha256=digest,
        seed=SEED,
        python=platform.python_version(),
        numpy=np.__version__,
        platform=platform.platform(),
        replicas=5,
        frames=400,
        stride_ns=1,
        events=sum(r["event"] for r in rows),
        known_events=sum(r["event"] and not r["unknown"] for r in rows),
        known_ties=sum(r["ties"] > 1 and not r["unknown"] for r in rows),
        training_events=sum(sum(model[s]["events"]) for s in sm.STATES),
        supported=False,
        synthetic_max_abs_error=error,
        scenario_samples=1000,
        scenario_switches=sum(r["event"] for r in samples),
        seconds=dict(
            read_and_extract=parsed - start,
            fit=fitted - parsed,
            score_and_write=evaluated - fitted,
            sample_1000=drawn - evaluated,
            write_draws=saved - drawn,
            synthetic=perf_counter() - saved,
            total_before_summary=perf_counter() - start,
        ),
    )
    json_out(out, "summary.json", summary)
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    run(parser.parse_args().out)
