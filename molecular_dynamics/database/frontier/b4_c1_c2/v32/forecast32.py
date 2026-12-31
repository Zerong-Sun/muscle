"""Public replica shift experiment. Each estimate is a vector of empirical frequencies."""

from __future__ import annotations

import argparse
import csv
import hashlib
import importlib.util
import json
import platform
from pathlib import Path
from time import perf_counter

import numpy as np

HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("v25_events32", HERE.parent / "v25/events25.py")
e = importlib.util.module_from_spec(spec)
spec.loader.exec_module(e)
DOMAINS = tuple(p.stem for p, _ in e.sources())


def save(path, rows):
    with path.open("x", newline="") as f:
        w = csv.DictWriter(f, fieldnames=rows[0], lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def dump(path, data):
    path.write_text(json.dumps(data, allow_nan=False, indent=2) + "\n")


def verify():
    for file in ("sources.sha256", "protocol.sha256", "prior.sha256"):
        for line in (HERE / file).read_text().splitlines():
            sha, name = line.split()
            if hashlib.sha256((HERE / name).read_bytes()).hexdigest() != sha:
                raise ValueError(f"input mismatch: {name}")


def records(d, replica):
    """Full, prefix and suffix use the same causal clock and disjoint outcomes."""
    _, full = e.trajectory(d, replica, "history")
    _, prefix = e.trajectory(d[:200], replica, "history")
    sets = {
        "full": (d, full),
        "prefix": (d[:200], prefix),
        "suffix": (d[200:], [r for r in full if r["start"] >= 200]),
    }
    result = {}
    for part, (obs, windows) in sets.items():
        result[part] = {"occupancy": np.bincount(e.labels(obs) + 1, minlength=3)}
        for s, side in ((-1, "closed"), (1, "open")):
            group = [r for r in windows if r["state"] == s]
            unique = {r["start"] + r["jumps"][0][0]: r["jumps"][0][1] for r in group if r["jumps"]}
            labels = [int(e.vector(s, r["jumps"])[:13].argmax()) for r in group]
            result[part][side] = np.bincount(labels, minlength=13)
            result[part][side + "_marks"] = np.bincount(list(unique.values()), minlength=4)
    return result


def frequency(x):
    if not x.sum():
        raise ValueError("empty frequency")
    return x / x.sum()


def bounds(counts):
    """Sensitivity of a mean if one further contributor has an arbitrary distribution."""
    counts = np.asarray(counts)
    valid = counts[counts.sum(axis=1) > 0].astype(float)
    n, k = valid.shape
    probabilities = valid / valid.sum(axis=1, keepdims=True)
    lower = probabilities.sum(axis=0) / (n + 1)
    upper = lower + 1.0 / (n + 1)
    mean = probabilities.mean(axis=0) if n else np.full(k, 1.0 / k)
    agree = (probabilities.min(axis=0) > 0.5) & (lower > 0.5) if n >= 2 else np.zeros(k, bool)
    winner = int(np.argmax(agree)) if agree.any() else -1
    return dict(
        n=n,
        minimum=int(valid.sum(axis=1).min()) if n else 0,
        lower=lower,
        upper=upper,
        majority=winner,
        equal=mean,
        pooled=frequency(valid.sum(axis=0)) if n else mean,
        shrink=lower + 1.0 / ((n + 1) * k),
    )


def predictions(train, prefix):
    b = bounds(train)
    if prefix is not None:
        include = prefix.sum() > 0
        observed = frequency(prefix) if include else b["equal"]
        combined = (b["equal"] * b["n"] + observed) / (b["n"] + 1) if include else b["equal"]
        return {"equal": b["equal"], "prefix": observed, "adapt": combined}, b
    p = {key: b[key] for key in ("pooled", "equal", "shrink")}
    if train.shape[1] == 13:
        p["hierarchy"] = b["lower"] + np.r_[np.full(12, 1.0 / 24), 0.5] / (b["n"] + 1)
    return p, b


def array(x):
    return json.dumps(x.tolist(), separators=(",", ":"))


def evaluate(replica, roles, data, split, domain, tables):
    mode = "suffix" if split == "prefix" else "full"
    for task in ("occupancy", "closed", "open"):
        train = np.stack([data[r]["full"][task] for r in roles])
        test = data[replica][mode][task]
        prefix = data[replica]["prefix"][task] if split == "prefix" else None
        predictions_by_method, b = predictions(train, prefix)
        meta = dict(
            domain=domain, split=split, replica=replica, task=task, train="|".join(map(str, roles))
        )
        if split != "prefix":
            marks = task + "_marks"
            if task != "occupancy":
                x = np.stack([data[r]["full"][marks] for r in roles])
                z = data[replica][mode][marks]
                a = bounds(x)
                emit = a["minimum"] >= 2 and 0 <= a["majority"] < 3
                tables["channels"].append(
                    dict(
                        **meta,
                        contributors=a["n"],
                        fewest=a["minimum"],
                        counts=array(x),
                        test_counts=array(z),
                        lower=array(a["lower"]),
                        majority=a["majority"],
                        emit=emit,
                        correct=(z[a["majority"]] > 0.5 * z.sum()) if emit and z.sum() else None,
                    )
                )
            if task == "occupancy":
                tables["majorities"].append(
                    dict(
                        **meta,
                        lower=array(b["lower"]),
                        winner=b["majority"],
                        test_winner=int(test.argmax()) if test.max() > test.sum() / 2 else -1,
                        correct=(test[b["majority"]] > 0.5 * test.sum())
                        if b["majority"] >= 0
                        else None,
                    )
                )
        for method, p in predictions_by_method.items():
            details = dict(
                **meta,
                method=method,
                contributors=b["n"],
                train_counts=array(train),
                prefix_n=int(prefix.sum()) if prefix is not None else None,
                n=int(test.sum()),
                forecast=array(p),
                lower=array(b["lower"]),
                upper=array(b["upper"]),
                target_counts=array(test),
            )
            criteria = dict(
                error=None,
                brier=None,
                first_error=None,
                first_brier=None,
                inside=None,
                worst_gap=None,
            )
            if test.sum():
                y = frequency(test)
                error = ((p - y) ** 2).sum()
                criteria.update(
                    error=error,
                    brier=error + 1 - y @ y,
                    inside=int(((b["lower"] <= y + 1.0e-12) & (y <= b["upper"] + 1.0e-12)).all()),
                    worst_gap=float(
                        np.maximum(0, np.maximum(b["lower"] - y, y - b["upper"])).max()
                    ),
                )
                if task != "occupancy":
                    # The 13th probability is survival; complements give the first switch.
                    fe = (p[12] - y[12]) ** 2
                    criteria.update(first_error=fe, first_brier=fe + y[12] * (1 - y[12]))
            tables["predictions"].append(dict(**details, **criteria))


def aggregate(rows):
    out = []
    for split in ("fixed", "loo", "prefix"):
        for mode in ("occupancy", "event"):
            subset = [
                r
                for r in rows
                if r["split"] == split
                and (r["task"] == "occupancy") == (mode == "occupancy")
                and r["n"]
            ]
            for method in sorted({r["method"] for r in subset}):
                for domain in DOMAINS:
                    group = [r for r in subset if r["method"] == method and r["domain"] == domain]
                    score = dict(
                        split=split,
                        task=mode,
                        method=method,
                        domain=domain,
                        windows=sum(r["n"] for r in group),
                        replicas=len({r["replica"] for r in group}),
                        groups=len(group),
                        inside=sum(r["inside"] for r in group),
                    )
                    for field in ("error", "brier", "first_error", "first_brier"):
                        per_rep = []
                        for rep in sorted({r["replica"] for r in group}):
                            valid = [
                                r for r in group if r["replica"] == rep and r[field] is not None
                            ]
                            if valid:
                                per_rep.append(
                                    np.average(
                                        [r[field] for r in valid], weights=[r["n"] for r in valid]
                                    )
                                )
                        score[field] = np.mean(per_rep) if per_rep else None
                    out.append(score)
    return out


def compare(domains):
    out = []
    for split, task, method in sorted({(r["split"], r["task"], r["method"]) for r in domains}):
        subset = [r for r in domains if r["split"] == split and r["task"] == task]
        baseline = [r for r in subset if r["method"] == "equal"]
        group = [r for r in subset if r["method"] == method]
        assert [r["domain"] for r in group] == [r["domain"] for r in baseline]
        for metric in ("error", "first_error"):
            if group[0][metric] is None:
                continue
            x = np.array([r[metric] for r in group])
            y = np.array([r[metric] for r in baseline])
            out.append(
                dict(
                    split=split,
                    task=task,
                    method=method,
                    metric=metric,
                    mean=x.mean(),
                    mean_delta=(x - y).mean(),
                    worst_delta=(x - y).max(),
                    win=int((x < y - 1.0e-12).sum()),
                    pilot_improved=bool(x.mean() < y.mean() and (x - y).max() <= 0.01),
                )
            )
    return out


def run(out):
    t = perf_counter()
    verify()
    out.mkdir(exist_ok=False, parents=True)
    tables = {key: [] for key in ("predictions", "majorities", "channels", "counts")}
    for domain in DOMAINS:
        model = e.load_model(domain)
        x = e.load_refs(domain)
        data = []
        for k, dist in enumerate(e.distances(x, model["pairs"])):
            report = records(dist, k)
            data.append(report)
            for part, items in report.items():
                tables["counts"].append(
                    dict(
                        domain=domain,
                        replica=k,
                        period=part,
                        **{a: array(v) for a, v in items.items()},
                    )
                )
        for k in range(5):
            if k >= 2:
                evaluate(k, [0, 1], data, "fixed", domain, tables)
                evaluate(k, [0, 1], data, "prefix", domain, tables)
            evaluate(k, [j for j in range(5) if j != k], data, "loo", domain, tables)
    tables["domains"] = aggregate(tables["predictions"])
    tables["scores"] = compare(tables["domains"])
    for name, rows in tables.items():
        save(out / (name + ".csv"), rows)
    dump(
        out / "costs.json",
        dict(
            python=platform.python_version(),
            numpy=np.__version__,
            elapsed_s=perf_counter() - t,
            time_authorized=False,
        ),
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("output", type=Path)
    run(p.parse_args().output)
