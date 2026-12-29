"""Post-release sensitivity to connected groups and reference velocity."""

import argparse
import csv
import io
import itertools
import math
from collections import defaultdict
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
BASE = ROOT / "results/2026-12-29/run-01"
METHODS = ("geometry", "physics", "hybrid", "esm")
METRICS = ("contact_mae", "rmsf_mae_nm")


def read(name):
    with (BASE / name).open() as stream:
        return list(csv.DictReader(stream))


def paired_draws(groups):
    """Each group is [domain, velocity, endpoint]. Draw groups first, then velocities."""
    n = len(groups)
    k = groups[0].shape[1]
    if (
        n not in (2, 4)
        or k not in (1, 2)
        or any(g.shape[1:] != groups[0].shape[1:] for g in groups)
    ):
        raise ValueError("unexpected design")
    if k == 2 and any(len(x) != 1 for x in groups):
        raise ValueError("unregistered dependence between domains")
    choices = []
    counts = []
    for g in groups:
        for idx in itertools.product(range(k), repeat=k):
            choices.append(g[:, idx, :].mean(axis=1).sum(axis=0))
            counts.append(len(g))
    permutations = np.indices((len(choices),) * n).reshape(n, -1).T
    sums = np.array(choices)[permutations].sum(axis=1)
    return sums / np.array(counts)[permutations].sum(axis=1)[:, None]


def analyze(scores, axis):
    temp = "348" if axis == "temperature" else "320"
    matched = defaultdict(dict)
    for row in scores:
        if row["temperature_K"] != temp:
            continue
        if (axis in {"temperature", "post_cutoff"} and row["axis"] == "velocity") or (
            axis not in {"temperature", "post_cutoff"} and row["axis"] != axis
        ):
            continue
        key = (row["component"], row["domain"], row["velocity"])
        method = row["method"]
        if row["refusal"] or method in matched[key]:
            raise ValueError("incomplete or duplicate answers cannot be dropped")
        matched[key][method] = np.array([float(row[k]) for k in METRICS])
    by_domain = defaultdict(dict)
    for (component, name, seed), data in matched.items():
        if set(data) != {"nearest", *METHODS} or not np.isfinite(list(data.values())).all():
            raise ValueError("unpaired results")
        by_domain[component, name][seed] = np.concatenate(
            [data[m] - data["nearest"] for m in METHODS]
        )
    blocks = defaultdict(list)
    for (component, _), data in sorted(by_domain.items()):
        expected = ["21902"] if axis == "velocity" else ["31901", "31902"]
        if sorted(data) != expected:
            raise ValueError("missing or incorrect reference")
        blocks[component].append([data[s] for s in expected])
    sizes = {"velocity": 5, "topology": 2, "family": 2, "post_cutoff": 4, "temperature": 4}
    if len(by_domain) != sizes[axis]:
        raise ValueError("missing domain")
    groups = [np.array(v) for v in blocks.values()]
    observed = np.concatenate(groups).mean(axis=(0, 1))
    draws = paired_draws(groups)
    # Family-wise empirical upper percentiles across eight contrasts within each axis.
    q = 1 - 0.05 / len(observed)
    lower, upper, joint = np.quantile(draws, [0.025, 0.975, q], axis=0, method="inverted_cdf")
    for j, (method, metric) in enumerate(itertools.product(METHODS, METRICS)):
        yield dict(
            axis=axis,
            temperature_K=temp,
            method=method,
            metric=metric,
            exposure="unknown" if method == "esm" else "no_pretraining",
            domains=len(by_domain),
            components=len(groups),
            draws=len(draws),
            delta=round(observed[j], 10),
            lo=round(lower[j], 10),
            hi=round(upper[j], 10),
            upper_percentile=q,
            upper=round(joint[j], 10),
            both_upper_nonpositive=bool((joint[2 * (j // 2) : 2 * (j // 2) + 2] <= 0).all()),
        )


def report():
    previous = {
        (r["axis"], r["method"], r["metric"]): float(r["mean_delta"]) for r in read("paired.csv")
    }
    scores = read("scores.csv")
    data = []
    for axis in ("velocity", "family", "topology", "post_cutoff", "temperature"):
        for row in analyze(scores, axis):
            old = previous[axis, row["method"], row["metric"]]
            if not math.isclose(old, row["delta"], abs_tol=1e-9):
                raise ValueError("mean differs from frozen paired errors")
            data.append(row)
    text = io.StringIO()
    writer = csv.DictWriter(text, fieldnames=data[0], lineterminator="\n")
    writer.writeheader()
    writer.writerows(data)
    return text.getvalue()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    dest = BASE.parent / "acceptance-01/paired_velocity.csv"
    text = report()
    if parser.parse_args().check:
        if dest.read_text() != text:
            raise ValueError("archived contrasts differ")
    else:
        dest.parent.mkdir(parents=True, exist_ok=True)
        with dest.open("x") as stream:
            stream.write(text)
