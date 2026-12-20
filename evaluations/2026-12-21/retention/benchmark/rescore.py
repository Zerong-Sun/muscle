"""Recalculate retrospective evidence tables from anonymous historical summaries.
No fitting or prediction. Standard-library Python 3.10+.
"""

import csv
import hashlib
import io
import itertools
import json
import math
from collections import Counter
from pathlib import Path
from statistics import mean

ROOT = Path(__file__).resolve().parent
METHODS = ("equal", "simple_count", "fixed")
LABELS = ("correct", "tied", "wrong")
GAPS = (0, 0.5, 1, 1.5, 2, 2.5, 3, 4, 5, 10)
METRICS = (
    "ordinary",
    "weighted",
    "loss",
    "reversed",
    "tie_rate",
    "choice_rate",
    "decided_error",
    "decided_loss",
    "cap5",
    "cap10",
    "unique_weighted",
    "unique_ordinary",
    "unique_loss",
    "excess_loss",
)


def validate(test, msg="invalid evidence"):
    if not test:
        raise ValueError(msg)


def check(a, b):
    validate(math.isclose(float(a), float(b), abs_tol=1e-8, rel_tol=1e-10), f"{a} != {b}")


def read(path):
    with path.open(encoding="utf-8-sig") as f:
        return list(csv.DictReader(f))


def packed(rows):
    text = io.StringIO()
    c = csv.DictWriter(text, fieldnames=list(rows[0]), lineterminator="\n")
    c.writeheader()
    for row in rows:
        c.writerow({k: round(x, 9) if isinstance(x, float) else x for k, x in row.items()})
    return text.getvalue().encode("utf-8-sig")


def ratio(x, y):
    return x / y if y else None


def sumcol(rows, col):
    return math.fsum(float(z[col]) for z in rows)


def metrics(rows):
    """Rows summarize disjoint groups with the same method and same cut."""
    rows = list(rows)
    n = int(sumcol(rows, "n"))
    total = int(sumcol(rows, "n_total"))

    def parts(prefix):
        v = [sumcol(rows, (prefix + "_" if prefix else "") + k) for k in LABELS]
        validate(min(v) >= 0, "negative count or weight")
        return v

    def credit(prefix):
        c, t, w = parts(prefix)
        return ratio(c + 0.5 * t, c + t + w)

    c, t, w = parts("")
    check(n, c + t + w)
    check(n, sum(sumcol(rows, k) for k in LABELS))
    cg, tg, wg = parts("gap")
    gap = cg + tg + wg
    if n:
        validate(gap > 0)
    else:
        check(gap, 0)
    loss = wg + 0.5 * tg
    caploss = parts("pair_gap")
    delta = float(rows[0]["margin"])
    excess = loss - delta * (w + t / 2)
    validate(excess >= -1e-7, "inconsistent margin")
    result = dict(
        n=n,
        n_total=total,
        keep=n / total,
        gap_sum=gap,
        correct=int(c),
        tied=int(t),
        wrong=int(w),
        ordinary=credit(""),
        weighted=credit("gap"),
        loss=ratio(loss, n),
        reversed=ratio(w, n),
        tie_rate=ratio(t, n),
        choice_rate=ratio(c + w, n),
        decided_error=ratio(w, c + w),
        decided_loss=ratio(wg, c + w),
        cap5=credit("cap5"),
        cap10=credit("cap10"),
        unique_weighted=credit("pair_gap"),
        unique_ordinary=credit("pair_equal"),
        unique_loss=ratio(caploss[2] + 0.5 * caploss[1], sum(parts("pair_equal"))),
        excess_loss=ratio(excess, total),
    )
    if n:
        check(result["loss"], gap / n * (1 - result["weighted"]))
        check(result["ordinary"], 1 - result["reversed"] - 0.5 * result["tie_rate"])
    return result


def bootstrap(d):
    """Ordered cluster draws, grouped by index multiset. Left-inverse empirical quantile."""
    n = len(d)
    validate(2 <= n <= 7)
    samples = []
    for selection in itertools.combinations_with_replacement(range(n), n):
        weight = math.factorial(n)
        for count in Counter(selection).values():
            weight //= math.factorial(count)
        samples.append((math.fsum(d[i] for i in selection) / n, weight))
    samples.sort()
    check(sum(f for _, f in samples), n**n)

    def q(p):
        w = 0
        for score, f in samples:
            w += f
            if w >= p * n**n:
                return score

    lo, hi = q(0.025), q(0.975)
    dropped = [mean(d[:i] + d[i + 1 :]) for i in range(n)]
    return dict(
        estimate=mean(d),
        lower=lo,
        upper=hi,
        wins=sum(x > 1e-12 for x in d),
        sources=n,
        draws=n**n,
        drop_min=min(dropped),
        drop_max=max(dropped),
    )


def compute(root=ROOT):
    def load(k):
        return read(root / "evidence" / (k + ".csv"))

    material = load("sums")
    ref = load("archive_sources")
    sources = [z["source"] for z in ref]
    validate(len(set(sources)) == len(ref) == 7)
    panels = {r["source"]: r["task"] for r in ref}
    owners = {r["source"]: r["group"] for r in ref}

    def key(z):
        return (z["source"], z["method"], float(z["margin"]))

    idx = {key(r): r for r in material}
    validate(len(idx) == len(material) == 270, "duplicate or missing rows")
    counts = load("replay_check")
    validate(len(set((x["source"], x["method"]) for x in counts)) == len(counts) == 27)
    for z in counts:
        match = idx[z["source"], z["method"], 0]
        for k in LABELS:
            check(z[k], z["previous_" + k])
            check(match[k], z[k])
    for z in ref:
        for m in METHODS:
            r = idx[z["source"], m, 0]
            check(r["n"], z["pairs"])
            for k, l in zip(LABELS, ("correct", "ties", "wrong")):
                check(r[k], z[m + "_" + l])
    archive = load("archive_coverage")
    validate(len(archive) == 70)
    for z in archive:
        for m in METHODS:
            check(idx[z["source"], m, float(z["excluded_gap_pp"])]["n"], z["comparisons"])
    scope = sorted(set(z["source"] for z in material))
    validate(set(scope) == set(sources) | {"CH1", "Hp"})
    bysource = []
    overview = []
    cuts = []
    removal = []
    cases = []
    for s in scope:
        external = s in sources
        methods = METHODS if external else ("equal", "simple_count", "transfer")
        for m in methods:
            last = None
            for t in GAPS:
                z = idx[s, m, t]
                validate(z["scope"] == ("external" if external else "study_holdout"))
                check(z["n_total"], idx[s, m, 0]["n"])
                validate(all(float(z[k]).is_integer() for k in LABELS))
                v = metrics([z])
                if last:
                    for k in LABELS:
                        validate(float(last[k]) >= float(z[k]))
                check(v["gap_sum"], sum(float(idx[s, "equal", t]["gap_" + k]) for k in LABELS))
                check(v["n"], idx[s, "equal", t]["n"])
                bysource.append(dict(scope=z["scope"], source=s, method=m, margin=t, **v))
                last = z
    table = {key(z): z for z in bysource}

    def average(items):
        return {
            k: mean(z[k] for z in items) if all(z[k] is not None for z in items) else None
            for k in METRICS
        }

    for t in GAPS:
        active = [s for s in sources if table[s, "fixed", t]["n"]]
        for m in METHODS:
            pooled = metrics(idx[s, m, t] for s in sources)
            included = [table[s, m, t] for s in active]
            macro = average(included)
            orig = average([table[s, m, 0] for s in active])
            denom = next(z for z in load("archive_margins") if float(z["excluded_gap_pp"]) == t)
            check(pooled["n"], denom["retained_comparisons"])
            base = metrics(idx[s, m, 0] for s in sources)
            for kind, x in [("source_mean", macro), ("all_pairs", pooled)]:
                same = orig if kind == "source_mean" else metrics(idx[s, m, 0] for s in active)
                matched = [r for r in included if r["choice_rate"] > 0]
                cuts.append(
                    dict(
                        margin=t,
                        method=m,
                        aggregation=kind,
                        sources=len(active),
                        sources_deciding=len(matched),
                        n=pooled["n"],
                        total=pooled["n_total"],
                        pair_coverage=pooled["keep"],
                        gap_coverage=pooled["gap_sum"] / base["gap_sum"],
                        same_sources_original=same["ordinary"],
                        **{k: x[k] for k in METRICS},
                    )
                )
            if t:
                continue

            def add(n, rs, method, unit, rs_agg):
                overview.append(
                    dict(
                        scope=n,
                        aggregation=unit,
                        method=method,
                        sources=len(rs),
                        n=sum(table[s, method, 0]["n"] for s in rs),
                        **{k: rs_agg[k] for k in METRICS},
                    )
                )

            for group in ["all"] + sorted(set(panels.values())):
                rs = [s for s in sources if group == "all" or panels[s] == group]
                add(group, rs, m, "all_pairs", metrics(idx[s, m, 0] for s in rs))
                add(group, rs, m, "source_mean", average([table[s, m, 0] for s in rs]))
            add(
                "all",
                sources,
                m,
                "applicant_mean",
                average(
                    [
                        average([table[s, m, 0] for s in sources if owners[s] == o])
                        for o in sorted(set(owners.values()))
                    ]
                ),
            )
            for s in sources:
                res = average([table[x, m, 0] for x in sources if x != s])
                removal.append(dict(omitted=s, method=m, **res))
    intervals = []
    sensitivity = []
    for m in METHODS[:2]:
        for k in ("weighted", "ordinary", "loss", "cap5", "cap10", "unique_weighted"):
            delta = [
                (table[s, "fixed", 0][k] - table[s, m, 0][k]) * (-1 if k == "loss" else 100)
                for s in sources
            ]
            intervals.append(dict(baseline=m, metric=k, **bootstrap(delta)))
        stress = [z for z in load("loss_sensitivity") if z["baseline"] == m]
        validate(len(stress) == 7 and len(set(z["source"] for z in stress)) == 7)
        for z in stress:
            s = z["source"]
            check(z["n"], table[s, m, 0]["n"])
            check(
                float(z["credit_sum"]) / float(z["n"]),
                table[s, m, 0]["loss"] - table[s, "fixed", 0]["loss"],
            )
        for mode in ("source_mean", "all_pairs"):

            def contrast(k):
                if mode == "source_mean":
                    return mean(float(z[k]) / float(z["n"]) for z in stress)
                return sumcol(stress, k) / sumcol(stress, "n")

            center, slope = contrast("credit_sum"), contrast("l1")
            for bound in (0, 0.1, 0.25, 0.5, 1, 2):
                sensitivity.append(
                    dict(
                        baseline=m,
                        aggregation=mode,
                        readout_bound_pp=bound,
                        loss_saved_pp=center,
                        radius_per_pp=slope,
                        lower=center - bound * slope,
                        upper=center + bound * slope,
                    )
                )
    statement = load("agreement")
    validate(len(statement) == 14)
    for src in sources:
        part = [z for z in statement if z["source"] == src]
        for k in ("n", *LABELS, "gap_sum"):
            check(sumcol(part, k), table[src, "fixed", 0][k])
        check(
            sumcol(part, "loss_sum"), table[src, "fixed", 0]["n"] * table[src, "fixed", 0]["loss"]
        )
    for subset in ("unanimous", "other", "all"):
        rs = [z for z in statement if z["subset"] == subset or subset == "all"]
        n = int(sumcol(rs, "n"))
        cases.append(
            dict(
                subset=subset,
                sources=len({z["source"] for z in rs if int(z["n"])}),
                n=n,
                coverage=n / 2837,
                wrong=int(sumcol(rs, "wrong")),
                tied=int(sumcol(rs, "tied")),
                ordinary=1 - (sumcol(rs, "wrong") + 0.5 * sumcol(rs, "tied")) / n,
                weighted=1 - sumcol(rs, "loss_sum") / sumcol(rs, "gap_sum"),
                loss=sumcol(rs, "loss_sum") / n,
            )
        )
    return {
        "overview": overview,
        "margins": cuts,
        "sources": [z for z in bysource if z["scope"] == "external"],
        "transfer": [z for z in bysource if z["scope"] == "study_holdout"],
        "intervals": intervals,
        "leave_one": removal,
        "reading_error": sensitivity,
        "agreement": cases,
    }


def verify(root=ROOT):
    files = json.loads((root / "checks.json").read_text())["sha256"]
    for f, sha in files.items():
        validate(hashlib.sha256((root / f).read_bytes()).hexdigest() == sha, "Changed file " + f)
    for k, rs in compute(root).items():
        validate(
            (root / "data" / (k + ".csv")).read_bytes() == packed(rs), "Recomputation differs: " + k
        )
    print("All retrospective result tables match.")


if __name__ == "__main__":
    verify()
