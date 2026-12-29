"""Second process. Score frozen predictions only; never re-launch the search."""

import csv
import json
import math
import statistics
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
from field import CASES, A, roots
from run import HERE, SEEDS, SOURCES, digest, write_csv
from search import ARMS, COST, ROUNDS, STEPS, STRIDE, screen


def check(out):
    frozen = json.loads((out / "freeze.json").read_text())
    if frozen["source"] != {name: digest(HERE / name) for name in SOURCES}:
        raise ValueError("Code version differs from the frozen one")
    for name in ["predictions.csv", "paths.npz", "costs.csv"]:
        if digest(out / name) != frozen["files"][name]:
            raise ValueError(f"Frozen file changed: {name}")


def match(z, paths, hidden):
    for label, center in enumerate(hidden, 1):
        near = abs(paths[1:] - center) <= 0.65
        if abs(z - center) <= 0.5 and near[:, -1].all() and (near.sum(axis=1) >= 6).all():
            return label
    return 0


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def score(out):
    check(out)
    rows = read(out / "predictions.csv")
    with np.load(out / "paths.npz") as f:
        frames = f["paths"]
    if frames.shape != (len(rows), 3, STEPS // STRIDE) or not np.isfinite(frames).all():
        raise ValueError("Incomplete or invalid paths")
    groups = defaultdict(list)
    for row, paths in zip(rows, frames, strict=True):
        key = row["case"], int(row["seed"]), row["arm"]
        i = len(groups[key])
        z, candidate, p1, p2 = screen(A, paths)
        call = candidate * p1 * p2
        expected = [i, (i + 1) * COST, candidate, p1, p2, call]
        if [
            int(row[k]) for k in ("launch", "spent", "candidate", "retain1", "retain2", "call")
        ] != expected or complex(float(row["x"]), float(row["y"])) != z:
            raise ValueError("Cannot reproduce frozen decisions")
        # Candidate labels remain outside the search. 0 means no matching hidden basin.
        label = match(z, paths, roots(key[0])) if call else 0
        groups[key].append((candidate, candidate * (p1 + p2), call, label))
    expected_keys = {
        (case, 31000 + c * SEEDS + s, arm)
        for c, case in enumerate(CASES)
        for s in range(SEEDS)
        for arm in ARMS
    }
    if set(groups) != expected_keys or any(len(g) != ROUNDS for g in groups.values()):
        raise ValueError("Incomplete inventory")

    discoveries, per_target = [], []
    for (case, seed, arm), g in groups.items():
        key = dict(case=case, seed=seed, arm=arm)
        labels = [label for *_, label in g]
        truth = len(roots(case))
        total = sum(r[2] for r in g)
        hits = [index * COST for index, label in enumerate(labels, 1) if label]
        discoveries.append(
            dict(
                **key,
                n_hidden=truth,
                unique=len(set(labels) - {0}),
                candidates=sum(r[0] for r in g),
                retained=sum(r[1] for r in g),
                calls=total,
                false_calls=total - len(hits),
                first_forces=hits[0] if hits else "",
                observed_forces=hits[0] if hits else COST * ROUNDS,
                censored=int(not hits) if truth else "",
                hit_labels="".join(str(i) for i in labels),
            )
        )
        for k in range(1, truth + 1):
            per_target.append(
                dict(
                    **key,
                    target=k,
                    first_forces=(labels.index(k) + 1) * COST if k in labels else "",
                    observed_forces=(labels.index(k) + 1) * COST if k in labels else COST * ROUNDS,
                    censored=int(k not in labels),
                )
            )
    return discoveries, per_target


def wilson(k, n):
    z = 1.95996398454
    center = (k + z**2 / 2) / (n + z**2)
    margin = z * math.sqrt(k * (1 - k / n) + z**2 / 4) / (n + z**2)
    return round(max(0, center - margin), 6), round(min(1, center + margin), 6)


def summarize(discoveries):
    curves, summary = [], []
    for case in CASES:
        truth = len(roots(case))
        for arm in ARMS:
            g = [r for r in discoveries if (r["case"], r["arm"]) == (case, arm)]
            n = len(g)
            key = dict(case=case, arm=arm, seeds=n, n_hidden=truth)
            for i in range(1, ROUNDS + 1):
                counts = [len(set(r["hit_labels"][:i]) - {"0"}) for r in g]
                k = sum(c > 0 for c in counts)
                all_hits = sum(c == truth for c in counts) if truth else ""
                lo, hi = wilson(k, n) if truth else ("", "")
                point = dict(
                    **key,
                    forces=i * COST,
                    any_hit=k if truth else "",
                    any_lo=lo,
                    any_hi=hi,
                    all_hit=all_hits,
                    unique_sum=sum(counts),
                    recall=round(sum(counts) / n / truth, 6) if truth else "",
                )
                curves.append(point)
            candidates = sum(r["candidates"] for r in g)
            retained = sum(r["retained"] for r in g)
            calls = sum(r["calls"] for r in g)
            false = sum(r["false_calls"] for r in g)
            any_false = sum(r["false_calls"] > 0 for r in g)
            flo, fhi = wilson(any_false, n)
            ordered = sorted(r["first_forces"] for r in g if r["first_forces"])
            summary.append(
                dict(
                    **point,
                    median_first=ordered[n // 2 - 1] if len(ordered) >= n // 2 else "",
                    mean_observed=statistics.mean(r["observed_forces"] for r in g) if truth else "",
                    candidates=candidates,
                    retained=retained,
                    calls=calls,
                    false_calls=false,
                    any_false=any_false,
                    false_lo=flo,
                    false_hi=fhi,
                )
            )
    return summary, curves


def paired(discoveries):
    """Resample entire seeds, keeping all arms and all branches together."""
    rows = []
    for case in CASES:
        if not roots(case):
            continue
        g = {(r["arm"], r["seed"]): r for r in discoveries if r["case"] == case}
        seeds = sorted({seed for _, seed in g})
        sample = np.random.default_rng(104).integers(len(seeds), size=(10000, len(seeds)))
        for rounds in (4, ROUNDS):

            def recall(arm, rounds=rounds, g=g, seeds=seeds, case=case):
                return np.array(
                    [
                        len(set(g[arm, s]["hit_labels"][:rounds]) - {"0"}) / len(roots(case))
                        for s in seeds
                    ]
                )

            baseline = recall(ARMS[0])
            for arm in ARMS[1:]:
                delta = recall(arm) - baseline
                lo, hi = np.quantile(delta[sample].mean(axis=1), [0.025, 0.975])
                rows.append(
                    dict(
                        case=case,
                        forces=rounds * COST,
                        arm=arm,
                        baseline=ARMS[0],
                        recall_delta=delta.mean(),
                        lo=lo,
                        hi=hi,
                    )
                )
    return rows


def judge(out, dest):
    discoveries, targets = score(out)
    summary, curves = summarize(discoveries)
    dest.mkdir(parents=True, exist_ok=False)
    for name, rows in [
        ("paired", paired(discoveries)),
        ("discoveries", discoveries),
        ("targets", targets),
        ("summary", summary),
        ("curve", curves),
    ]:
        write_csv(dest / f"{name}.csv", rows)


if __name__ == "__main__":
    out = Path(sys.argv[1])
    judge(out, out / "scores")
