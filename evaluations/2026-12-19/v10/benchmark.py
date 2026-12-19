"""Retrospective, publication-level checks on paired measurements. No sequence inputs."""

import csv
import hashlib
import json
import math
import re
from collections import Counter, defaultdict
from pathlib import Path
from statistics import mean, median
from xml.etree import ElementTree as ET

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
S = ROOT / "properties/sources"
OLD = HERE.parents[1] / "2026-12-18"
FROZEN = OLD / "v8/frozen.json"
MODEL = "log_lad"


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def save(name, rows):
    with (HERE / (name + ".csv")).open("w", newline="") as fp:
        writer = csv.DictWriter(fp, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def group(rows, key):
    g = defaultdict(list)
    for r in rows:
        g[r[key]].append(r)
    return g


def all_cases():
    old = read(S / "v7_enz/thermal.csv") + read(S / "v7_history/thermal.csv")
    records = []
    for batch, source in [("v7", old)] + [
        (b, read(S / f"{b}_external/thermal.csv")) for b in ("v8", "v9", "v10")
    ]:
        time = "half_life_min" if batch == "v7" else "half_min"
        label = "paired" if batch == "v7" else "primary"
        valid = [
            r for r in source if r["status"] == label and r["temperature_c"] and float(r[time]) > 0
        ]
        for _, rr in group(valid, "panel").items():
            if not any(int(r["reference"]) for r in rr):
                continue
            (base,) = [r for r in rr if int(r["reference"])]
            for r in rr:
                if r == base:
                    continue
                assert all(r[k] == base[k] for k in ("temperature_c", "tm_method", "pmcid"))
                ratio = float(r[time]) / float(base[time])
                records.append(
                    dict(
                        batch=batch,
                        pmcid=r["pmcid"],
                        panel=r["panel"],
                        case_id="obs" + str(len(records) + 1).zfill(3),
                        temperature_c=r["temperature_c"],
                        x=round(float(r["tm_c"]) - float(base["tm_c"]), 9),
                        y=math.log(ratio),
                        near=int(0.9 <= ratio <= 1.1),
                        method=r["tm_method"],
                        locator=r["locator"],
                        ref_locator=base["locator"],
                    )
                )
    assert Counter(r["batch"] for r in records) == {"v7": 47, "v8": 27, "v9": 54, "v10": 11}
    return records


# Practical categories for stress testing, not sequence homology annotations.
BUCKETS = {
    "lipase_esterase": "13763107 6383135 9077275 9778158 3466181 7492553 6995580",
    "xylanase": "11618197 3907472 6659274 3299623",
    "other_carbohydrate_hydrolase": "4347658 9105970 4839689 9986629 8339078 7811066",
    "alginate_lyase": "12112969 9490058",
    "transferase": "5286519 6479498 8081293",
    "oxidoreductase": "5033358 5651918 13261307 5855647",
    "creatinase": "7568399 11685841",
    "other": "11380507 7821111 8461973 9399683 10165151",
}
RELATED = [("PMC6479498", "PMC8081293"), ("PMC11685841", "PMC7568399")]


def sources(cases):
    ids = set(group(cases, "pmcid"))
    label = {"PMC" + i: b for b, n in BUCKETS.items() for i in n.split()}
    assert ids == set(label)
    paths = {}
    for sub in ["v6_literature", "v8_external", "v9_external", "v10_external"]:
        allowed = {r["pmcid"] for r in read(S / sub / "papers.csv") if r["partition"] == "open"}
        for d in read(S / sub / "documents.csv"):
            p = d["pmcid"]
            if d["kind"] == "article" and p in ids:
                assert p in allowed
                paths[p] = ROOT / d["local_file"]
                assert hashlib.sha256(paths[p].read_bytes()).hexdigest() == d["sha256"]

    def normalized(txt):
        return re.sub(r"[\W_]", "", txt.casefold())

    authors = {}
    for p in ids:
        ns = ET.parse(paths[p]).findall("./front/article-meta/contrib-group/contrib/name")
        authors[p] = {
            (normalized(n.findtext("surname", "")), normalized(n.findtext("given-names", "")))
            for n in ns
            if n.findtext("surname") and n.findtext("given-names")
        }
    edges = []
    for i, p in enumerate(sorted(ids)):
        for q in sorted(ids)[i + 1 :]:
            shared = authors[p] & authors[q]
            related = (p, q) in RELATED or (q, p) in RELATED
            if shared or related:
                edges.append(
                    dict(pmcid=p, other=q, n_same_names=len(shared), parent_flag=int(related))
                )
    return label, edges


def components(ids, edges, labels=None):
    tags = {p: p for p in ids}
    for p in sorted(ids):
        for q in sorted(ids):
            if p >= q:
                continue
            if (labels and labels[p] == labels[q]) or any(
                e["pmcid"] == p and e["other"] == q for e in edges
            ):
                a, b = tags[p], tags[q]
                tags = {k: min(a, b) if t in {a, b} else t for k, t in tags.items()}
    return tags


def wmedian(vals):
    v = sorted((y, w) for y, w in vals if w > 0)
    total = sum(w for _, w in v)
    run = 0
    for y, w in v:
        run += w
        if run >= total / 2 - 1e-10:
            return y
    raise ValueError("No positive weight")


def squash(x):
    return math.copysign(math.log1p(abs(x)), x)


def fit(rows):
    weights = []
    slopes = []
    for paper in group(rows, "pmcid").values():
        partitions = group(paper, "panel")
        weighted = [
            (r["x"], r["y"], 1 / (len(partitions) * len(part)))
            for part in partitions.values()
            for r in part
        ]
        weights += weighted
        xx = sum(w * x * x for x, _, w in weighted)
        if xx > 0:
            slopes.append(sum(w * x * y for x, y, w in weighted) / xx)

    def lad(f):
        return wmedian((y / f(x), w * abs(f(x))) for x, y, w in weights if x)

    return dict(
        no_change=0.0,
        mean=sum(w * y for _, y, w in weights) / sum(w for _, _, w in weights),
        median=wmedian((y, w) for _, y, w in weights),
        tm_linear=sum(w * x * y for x, y, w in weights) / sum(w * x * x for x, _, w in weights),
        tm_median=median(slopes),
        linear_lad=lad(float),
        log_lad=lad(squash),
    )


def estimate(params, x):
    return {
        m: v * (squash(x) if m == MODEL else 1.0 if m in ("no_change", "median", "mean") else x)
        for m, v in params.items()
    }


def split(rows, labels, edges):
    history = [r for r in rows if r["batch"] != "v10"]
    old_ids = set(group(history, "pmcid"))
    for name, folds in [
        ("paper", {p: p for p in old_ids}),
        ("source", components(old_ids, edges)),
        ("category", components(old_ids, edges, labels)),
    ]:
        for tag in sorted(set(folds.values())):
            yield (
                name,
                tag,
                [r for r in history if folds[r["pmcid"]] != tag],
                [r for r in history if folds[r["pmcid"]] == tag],
            )
    for b in ["v8", "v9"]:
        yield (
            "replay_" + b,
            b,
            [r for r in history if r["batch"] == "v7"],
            [r for r in history if r["batch"] == b],
        )
    whole = components(set(group(rows, "pmcid")), edges)
    test = [r for r in rows if r["batch"] == "v10"]
    blocked = {whole[t["pmcid"]] for t in test}
    train = [r for r in history if whole[r["pmcid"]] not in blocked]
    yield "new", "external", train, test


def evaluate(rows, labels, edges):
    pred, folds = [], []
    ids = {r["pmcid"] for r in rows if r["batch"] != "v10"}
    tags = {**components(set(group(rows, "pmcid")), edges), **components(ids, edges)}
    for scheme, fold, train, test in split(rows, labels, edges):
        seen = set(group(train, "pmcid"))
        held = set(group(test, "pmcid"))
        assert not seen & held
        pars = fit(train)
        if scheme.startswith("replay"):
            for k, v in json.loads(FROZEN.read_text())["thermal"].items():
                assert abs(v - pars[k]) < 1e-8
                pars[k] = v
        folds.append(
            dict(
                scheme=scheme,
                fold=fold,
                n_train=len(seen),
                n_test=len(held),
                train="|".join(sorted(seen)),
                test="|".join(sorted(held)),
                **pars,
            )
        )
        for r in test:
            for m, z in estimate(pars, r["x"]).items():
                y = r["y"]
                pred.append(
                    dict(
                        scheme=scheme,
                        fold=fold,
                        source=tags[r["pmcid"]],
                        pmcid=r["pmcid"],
                        panel=r["panel"],
                        case_id=r["case_id"],
                        model=m,
                        predicted=z,
                        observed=y,
                        error=abs(z - y),
                        correct=int((y > 0) == (z > 0) and (y < 0) == (z < 0)),
                    )
                )
    return pred, folds


def paper_score(rows, metric):
    return mean(mean(x[metric] for x in g) for g in group(rows, "panel").values())


def aggregate(pred):
    scores, studies = [], []
    for scheme, part in group(pred, "scheme").items():
        for m, values in group(part, "model").items():
            blocks = group(values, "pmcid")
            papers = [
                dict(
                    scheme=scheme,
                    model=m,
                    pmcid=p,
                    source=data[0]["source"],
                    n=len(data),
                    mae=paper_score(data, "error"),
                    accuracy=paper_score(data, "correct"),
                )
                for p, data in sorted(blocks.items())
            ]
            studies += papers
            scores.append(
                dict(
                    scheme=scheme,
                    model=m,
                    papers=len(papers),
                    n=len(values),
                    mae=mean(r["mae"] for r in papers),
                    accuracy=mean(r["accuracy"] for r in papers),
                    correct=sum(r["correct"] for r in values),
                )
            )
    return scores, studies


def differences(by):
    rng = np.random.default_rng(20261219)
    result, sensitivity = [], []
    for scheme, rows in group(by, "scheme").items():
        models = group(rows, "model")
        for control in ["median", "tm_median", "linear_lad"]:
            pairs = []
            for r, t in zip(models[MODEL], models[control], strict=True):
                assert r["pmcid"] == t["pmcid"]
                pairs.append(dict(source=r["source"], diff=r["mae"] - t["mae"]))
            blocks = group(pairs, "source")
            total = np.array([sum(v["diff"] for v in g) for g in blocks.values()])
            n = np.array([len(g) for g in blocks.values()])
            lo = hi = ""
            if len(blocks) >= 5:
                chosen = rng.integers(0, len(n), size=(10000, len(n)))
                lo, hi = np.quantile(
                    total[chosen].sum(axis=1) / n[chosen].sum(axis=1), [0.025, 0.975]
                )
            for j, tag in enumerate(blocks):
                if n.sum() > n[j]:
                    sensitivity.append(
                        dict(
                            scheme=scheme,
                            control=control,
                            omit=tag,
                            delta=(total.sum() - total[j]) / (n.sum() - n[j]),
                        )
                    )
            result.append(
                dict(
                    scheme=scheme,
                    control=control,
                    source_groups=len(n),
                    papers=len(pairs),
                    wins=sum(p["diff"] < 0 for p in pairs),
                    delta=total.sum() / n.sum(),
                    lo=lo,
                    hi=hi,
                )
            )
    return result, sensitivity


def main():
    cases = all_cases()
    labels, edges = sources(cases)
    save("cases", cases)
    save("edges", edges)
    predictions, folds = evaluate(cases, labels, edges)
    save("folds", folds)
    save("predictions", predictions)
    scores, studies = aggregate(predictions)
    contrasts, omitted = differences(studies)
    for key, content in [
        ("scores", scores),
        ("studies", studies),
        ("contrasts", contrasts),
        ("omissions", omitted),
    ]:
        save(key, content)
    old = {r["pmcid"] for r in cases if r["batch"] != "v10"}
    tags = components(old, edges)
    coarse = components(old, edges, labels)
    save(
        "groups",
        [
            dict(
                pmcid=p,
                category=labels[p],
                source=tags.get(p, "new"),
                category_cluster=coarse.get(p, "new"),
            )
            for p in sorted(labels)
        ],
    )


if __name__ == "__main__":
    main()
