"""Nested paper holdout for pairwise direction scores. No model selection on outer folds."""

from collections import Counter, defaultdict
from functools import lru_cache
from pathlib import Path
import sys
import csv
import numpy as np
from statistics import mean

out = Path(__file__).resolve().parent
ext = out.parent / "alkali_external"
sys.path.insert(0, str(ext))
import evaluate as e

old = out.parents[1] / "2026-12-16/single_substitution"
obs = {r["observation_id"]: r for r in e.train + e.held}
paper = {
    **{v: k for k, v in e.papers.items()},
    "10.1093/protein/1.4.319": "BPN",
    "10.1046/j.1432-1033.2002.03153.x": "Sendai",
    "10.1128/AEM.71.6.3285-3293.2005": "GlcDH",
    "10.1186/s12896-016-0310-9": "Xyn11",
    "10.1038/s41598-024-57819-z": "XynR",
}
fam = {"PCL": "PCL lipase", "BSP165": "GH5"}
records = []
for batch, rows in [
    ("old", e.read(old / "single.csv")),
    (
        "new",
        [r for r in e.read(ext / "comparisons.csv") if r["run"] == "main" and int(r["direction"])],
    ),
]:
    for r in rows:
        a, b = obs[r["obs_a"]], obs[r["obs_b"]]
        p = paper[a["study_id"]]
        assert a["study_id"] == b["study_id"] and all(a[k] == b[k] for k in e.audit.AXES)
        ca, cb = [x["construct_id"] for x in (a, b)]
        u, w = e.chain(ca), e.chain(cb)
        (pos,) = [i for i, (x, y) in enumerate(zip(u, w), 1) if x != y]
        assert len(u) == len(w)
        ref = [float(r[m + ("_gap_pp" if batch == "new" else "")]) for m in e.models]
        records.append(
            dict(
                paper=p,
                batch=batch,
                family=fam.get(p, a.get("family_id")),
                site=p + "_" + str(pos + {"BSP165": 11, "XynR": -1}.get(p, 0)),
                pair="|".join(sorted((ca, cb))),
                temperature=float(a["exposure_temperature_c"]),
                ph=float(a["exposure_ph"]),
                a=r["obs_a"],
                b=r["obs_b"],
                truth=int(r["direction"]),
                ref=ref,
            )
        )
assert len(records) == 81 and len({r["pair"] for r in records}) == 37
papers = sorted({r["paper"] for r in records})
family = {r["paper"]: r["family"] for r in records}


def split(p, mode):
    if mode == "paper":
        return {p}
    if mode == "family":
        return {q for q in papers if family[p] == family[q]}
    if mode == "cluster" and family[p] in ("GH10", "GH11"):
        return {"XynA", "Xyn11", "XynR"}
    if mode == "archive" and p in e.papers:
        return {p}
    if mode in ("archive", "cluster") and p in ("XynR", "Xyn11"):
        return {"XynR", "Xyn11"}
    return {q for q in papers if family[p] == family[q]}


@lru_cache(None)
def fitted(exclude):
    t = [x for x in e.train if paper.get(x["study_id"]) not in exclude]
    h = [x for x in e.train + e.held if paper.get(x["study_id"]) in exclude]
    assert not {x["study_id"] for x in t} & {x["study_id"] for x in h}
    assert not {e.chain(i) for i in e.ids(t)} & {e.chain(i) for i in e.ids(h)}
    pred = e.predict(t, h)
    return {x["observation_id"]: np.array([pred[m][j] for m in e.models]) for j, x in enumerate(h)}


def compare(p, excluded):
    pred = fitted(frozenset(excluded))
    rows = []
    for r in records:
        if r["paper"] != p:
            continue
        diff = pred[r["a"]] - pred[r["b"]]
        sign = np.where(abs(diff) <= 1e-9, 0, np.sign(diff)) * r["truth"]
        m, k, s = (1 + sign) / 2
        vote = (1 + (1 if sum(sign == 1) >= 2 else -1 if sum(sign == -1) >= 2 else 0)) / 2
        rows.append(
            {
                **r,
                "M2": m,
                "kernel": k,
                "ESM": s,
                "vote": vote,
                "disagree": int(abs(m - s) == 1),
                "flat": (m + s) / 2,
                "diff": diff,
            }
        )
    return rows


def groups(rows, key):
    d = defaultdict(list)
    for r in rows:
        d[r[key]].append(r)
    return d


def weights(rs):
    pairs = Counter(r["pair"] for r in rs)
    n = {p: len(groups(g, "pair")) for p, g in groups(rs, "paper").items()}
    return np.array([1 / (pairs[r["pair"]] * n[r["paper"]]) for r in rs])


def probs(train, test, fields, penalty=1):
    # Estimated ESM win probability among disagreements, one weight unit per study.
    if not train:
        return np.full(len(test), 0.5)
    w = weights(train)
    families = sorted(groups(train, "family")) if "family" in fields else []

    def vec(r):
        return [r[f] for f in fields if f != "family"] + [int(r["family"] == f) for f in families]

    x = np.array([vec(r) for r in train + test], float)
    n = len(train)
    for j, f in enumerate(fields):
        if f == "family":
            continue
        mu = np.average(x[:n, j], weights=w)
        std = np.sqrt(np.average((x[:n, j] - mu) ** 2, weights=w))
        x[:, j] = (x[:, j] - mu) / std if std > 1e-8 else 0
    x = np.column_stack((np.ones(len(x)), x))
    tr = x[:n]
    y = np.array([r["ESM"] for r in train])
    beta = np.zeros(x.shape[1])
    reg = np.diag([0.25] + [penalty] * (len(beta) - 1))
    for _ in range(50):
        prob = 1 / (1 + np.exp(-tr @ beta))
        grad = tr.T @ (w * (prob - y)) + reg @ beta
        hess = tr.T @ ((w * prob * (1 - prob))[:, None] * tr) + reg
        beta -= np.linalg.solve(hess, grad)
        if max(abs(grad)) < 1e-10:
            break
    return 1 / (1 + np.exp(-x[n:] @ beta))


spec = {
    "constant": [],
    "temp": ["temperature"],
    "ph_only": ["ph"],
    "family_only": ["family"],
    "temp_ph": ["temperature", "ph"],
    "dynamic": ["temperature", "ph", "family"],
}
methods = ["M2", "ESM", "kernel", "vote", "flat", *spec, "weak", "strong"]


def run(mode, removed=frozenset(), block=frozenset()):
    res = []
    for p in papers:
        if p in removed or (block and p not in block):
            continue
        omit = split(p, mode) | removed | block
        test = compare(p, omit)
        if mode == "archive":
            assert max(max(abs(r["diff"] - r["ref"])) for r in test) < 1e-6
        inner = []
        for q in papers:
            if q in omit:
                continue
            inner.extend(r for r in compare(q, omit | split(q, mode)) if r["disagree"])
        assert not set(groups(inner, "paper")) & omit
        for name, fields in {**spec, "weak": spec["dynamic"], "strong": spec["dynamic"]}.items():
            for r, prob in zip(
                test, probs(inner, test, fields, {"weak": 0.1, "strong": 10}.get(name, 1))
            ):
                r[name] = (
                    r["ESM"] if prob > 0.500000001 else r["M2"] if prob < 0.499999999 else r["flat"]
                )
                if name == "dynamic":
                    r["w_ESM"] = prob
                if name == "temp":
                    r["temp_w_ESM"] = prob
        for r in test:
            r.update(
                mode=mode,
                omitted="|".join(sorted(omit)),
                inner_papers=len(groups(inner, "paper")),
                inner_n=len(inner),
            )
            del r["ref"], r["diff"]
        res += test
    return res


def write(name, rows):
    with (out / (name + ".csv")).open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        w.writeheader()
        for r in rows:
            w.writerow(
                {
                    k: round(float(v), 7) if isinstance(v, (float, np.floating)) else v
                    for k, v in r.items()
                }
            )


def score(rs, m, unit):
    if unit == "condition":
        return mean(r[m] for r in rs)
    if unit == "pair":
        return mean(score(g, m, "condition") for g in groups(rs, "pair").values())
    return mean(score(g, m, "pair") for g in groups(rs, unit).values())


def summary(rows, unit, **meta):
    return dict(
        **meta,
        unit=unit,
        n=len(rows),
        pairs=len(groups(rows, "pair")),
        sites=len(groups(rows, "site")),
        papers=len(groups(rows, "paper")),
        **{m: 100 * score(rows, m, unit) for m in methods},
    )


allrows = []
agg = []
details = []
for mode in ["paper", "archive", "family", "cluster"]:
    rs = run(mode)
    allrows += rs
    for subset, rows in [
        ("all", rs),
        ("disagree", [r for r in rs if r["disagree"]]),
        ("old", [r for r in rs if r["batch"] == "old"]),
        ("new", [r for r in rs if r["batch"] == "new"]),
    ]:
        for unit in ["condition", "pair", "site", "paper"]:
            agg.append(summary(rows, unit, mode=mode, subset=subset))
    for p, g in groups(rs, "paper").items():
        d = [r for r in g if r["disagree"]]
        details.append(
            summary(
                g,
                "pair",
                mode=mode,
                paper=p,
                family=g[0]["family"],
                conflicts=len(d),
                m2_wins=sum(r["M2"] for r in d),
                esm_wins=sum(r["ESM"] for r in d),
                dynamic_wins=sum(r["dynamic"] for r in d),
            )
        )
write("folds", allrows)
write("scores", agg)
write("per_paper", details)
main = [r for r in allrows if r["mode"] == "paper"]
dis = [r for r in main if r["disagree"]]
assert all(r[m] in (0, 1) for r in main for m in ("M2", "ESM"))
assert len(dis) == 47
write(
    "disagreements",
    [
        dict(
            axis=f,
            value=k,
            comparisons=len(g),
            papers=len(groups(g, "paper")),
            sequence_pairs=len(groups(g, "pair")),
            **{m: sum(r[m] for r in g) for m in ["M2", "ESM", "temp", "dynamic"]},
        )
        for f in ["temperature", "ph", "family"]
        for k, g in sorted(groups(dis, f).items())
    ],
)
write("sites", [summary(rs, "pair", site=s) for s, rs in sorted(groups(main, "site").items())])
stress = []
for p in papers:
    stress.append(summary(run("paper", removed={p}), "paper", test="drop_" + p))
high = {"BSP165", "BacPelA"}
stress.append(summary(run("paper", block=high), "paper", test="both_hot_held_out"))
stress.append(summary(run("paper", removed=high), "paper", test="ambient_only"))
write("stress", stress)
