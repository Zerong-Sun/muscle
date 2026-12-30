"""Retrospective rank audit only. No sequence generation or optimization."""

from itertools import combinations
from time import perf_counter

import numpy as np
from study import ROOT, bootstrap, read, write

E = ROOT / "evaluations/2026-12-26"
P = E / "alkali_dynamic/probabilities.csv"
M = E / "alkali_sampling/measurements.csv"
METHODS = ["standard", "static", "dynamic"]


def predict(out):
    data = [r for r in read(P) if r["mode"] == "heldout"]
    rows = []
    for name in sorted({r["protein"] for r in data}):
        group = [r for r in data if r["protein"] == name]
        for m in METHODS:
            t = perf_counter()
            p = np.array([float(r[m]) for r in group])
            assert abs(p.sum() - 1) < 1e-8 and min(p) >= 0
            for r, v in zip(group, p, strict=True):
                rows.append(
                    dict(
                        protein=name,
                        method=m,
                        code=r["code"],
                        p=v,
                        rank=1 + sum(p > v),
                        elapsed_s=perf_counter() - t,
                    )
                )
    write(out / "ranks.csv", rows)
    write(
        out / "control.csv",
        [
            dict(weight=w, left=(1 - w) * 0.9 + w * 0.1, right=(1 - w) * 0.2 + w * 0.8)
            for w in [0, 0.25, 0.5, 0.75, 1]
        ],
    )
    return [P]


def score(out):
    pred = read(out / "ranks.csv")
    control = read(out / "control.csv")
    assert [np.sign(float(r["left"]) - float(r["right"])) for r in control] == [1, 1, 0, -1, -1]
    measurements = read(M)
    detail = []
    for batch in sorted({r["batch"] for r in measurements}):
        ref = {r["code"]: r for r in measurements if r["batch"] == batch}
        name = next(iter(ref.values()))["protein"]
        base = {
            r["code"]: int(r["rank"])
            for r in pred
            if r["protein"] == name and r["method"] == "static"
        }
        for method in METHODS:
            t = perf_counter()
            p = {
                r["code"]: float(r["p"])
                for r in pred
                if r["protein"] == name and r["method"] == method
            }
            assert p.keys() == ref.keys()
            matched = []
            for a, b in combinations(p, 2):
                if float(ref[a]["low"]) > float(ref[b]["high"]):
                    sign = 1
                elif float(ref[b]["low"]) > float(ref[a]["high"]):
                    sign = -1
                else:
                    continue
                matched.append((1 + sign * np.sign(p[a] - p[b])) / 2)
            vals = {k: sum(p[a] * float(ref[a][k]) for a in p) for k in ["low", "mid", "high"]}
            detail.append(
                dict(
                    protein=name,
                    batch=batch,
                    method=method,
                    n=len(p),
                    changed=sum(
                        1 + sum(x > v for x in p.values()) != base[a] for a, v in p.items()
                    ),
                    pairs=len(matched),
                    concordance=np.mean(matched) if matched else "",
                    **vals,
                    elapsed_s=perf_counter() - t,
                )
            )
    write(out / "design_eval.csv", detail)
    by = []
    for name in sorted({r["protein"] for r in detail}):
        for method in METHODS:
            g = [r for r in detail if r["protein"] == name and r["method"] == method]
            by.append(
                dict(
                    protein=name,
                    method=method,
                    batches=len(g),
                    n=g[0]["n"],
                    changed=g[0]["changed"],
                    **{
                        k: np.mean([r[k] for r in g if r[k] != ""])
                        for k in ["concordance", "low", "mid", "high"]
                    },
                )
            )
    write(out / "parents.csv", by)
    summary = []
    for metric in ["mid", "concordance"]:
        for method in METHODS:
            val = np.array([r[metric] for r in by if r["method"] == method])
            for ref in ["static", "standard"]:
                b = np.array([r[metric] for r in by if r["method"] == ref])
                summary.append(
                    dict(
                        metric=metric, method=method, vs=ref, value=val.mean(), **bootstrap(val - b)
                    )
                )
    write(out / "summary.csv", summary)
    return [M]
