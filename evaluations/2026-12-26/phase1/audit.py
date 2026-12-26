"""Rebuild the descriptive study ledger and verify segregation of reserved sources."""

import csv
import hashlib
import io
import json
import sys
from collections import Counter, defaultdict
from itertools import combinations
from pathlib import Path

D = Path(__file__).resolve().parent
LOCAL = D.parents[2] / "outputs/properties/stage1_20261226"


def read(f):
    with (D / f).open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def csvstr(rows):
    s = io.StringIO()
    w = csv.DictWriter(s, fieldnames=list(rows[0]), lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
    return s.getvalue()


def check(condition, key):
    if not condition:
        raise ValueError(key)


def levels(s, n):
    v = list(map(float, s.split()))
    if len(v) == 1:
        v *= n
    check(len(v) == n, s)
    return v


def pairs(traces, sources):
    arms = defaultdict(dict)
    for r in traces:
        s = r["study"]
        vals = r["levels"].split()
        n = len(vals)
        check(s in sources and r["axis"] in ("T", "pH") and n > 1, s)
        for level, _x, y, lo, hi in zip(
            vals,
            r["xs"].split(),
            r["ys"].split(),
            levels(r["y0"], n),
            levels(r["y100"], n),
            strict=True,
        ):
            key = (s, r["series"], r["axis"], r["minutes"], float(level))
            check(r["arm"] not in arms[key] and lo > hi, key)
            arms[key][r["arm"]] = (
                round((lo - float(y)) * 100 / (lo - hi)),
                r["fixed_condition"],
                r["figure"],
            )
    rows = []
    for (s, series, axis, duration, level), values in arms.items():
        check(len(values) >= 2, (s, series, axis, level))
        control = sources[s]["thermal_control" if axis == "T" else "ph_control"]
        for a, b in combinations(sorted(values), 2):
            av, af, ag = values[a]
            bv, bf, bg = values[b]
            check(control != "none", s)
            if control == "fixed":
                check(af == bf and float(af) > 0, s)
            if control == "unknown":
                check(not af and not bf, s)
            if control == "optimum":
                check("optimum" in (af, bf), s)
            if control == "room":
                check(af == bf == "room", s)
            rows.append(
                dict(
                    study=s,
                    block=sources[s]["block"],
                    pair=f"{s}-{a}{b}",
                    series=series,
                    axis=axis,
                    level=level,
                    minutes=duration,
                    fixed_a=af,
                    fixed_b=bf,
                    control=control,
                    fig_a=ag,
                    fig_b=bg,
                    a_pct=av,
                    b_pct=bv,
                    separated_3pp=int(abs(av - bv) > 6),
                )
            )
    return rows


def summarize(rows):
    groups = defaultdict(list)
    for r in rows:
        groups[r["pair"], r["series"]].append(r)
    recap = []
    for (pair, series), g in sorted(groups.items()):
        result = dict(pair=pair, series=series, block=g[0]["block"])
        for axis in ("T", "pH"):
            rs = [r for r in g if r["axis"] == axis]
            result[axis + "_control"] = rs[0]["control"] if rs else "none"
            result[axis + "_n"] = len(rs)
            for margin in (0, 2, 3, 5):
                matched = defaultdict(set)
                for r in rs:
                    if not margin or abs(r["a_pct"] - r["b_pct"]) > 2 * margin:
                        matched[r["minutes"], r["fixed_a"], r["fixed_b"]].add(r["level"])
                result[f"{axis}_max_{margin}"] = max(map(len, matched.values()), default=0)
        recap.append(result)
    return recap


def endpoints(rows):
    """Contrast first and last common levels without selecting on observed gaps."""
    groups = defaultdict(list)
    for r in rows:
        if r["control"] == "fixed":
            key = (r["pair"], r["series"], r["axis"], r["minutes"], r["fixed_a"], r["fixed_b"])
            groups[key].append(r)
    result = []
    for (pair, series, axis, duration, a, b), group in sorted(groups.items()):
        if len(group) < 2 or a != b:
            continue
        first, *_, last = sorted(group, key=lambda r: float(r["level"]))
        start, end = (int(r["a_pct"]) - int(r["b_pct"]) for r in (first, last))
        result.append(
            dict(
                pair=pair,
                series=series,
                axis=axis,
                minutes=duration,
                other=a,
                first=first["level"],
                last=last["level"],
                first_gap_pp=start,
                last_gap_pp=end,
                change_pp=end - start,
                exceeds_12pp=int(abs(end - start) > 12),
            )
        )
    return result


def verify_reserve(sources, files=False):
    registered = read("holdout/register.csv")
    old = {r["pmcid"] for r in sources.values()} | {r["pmcid"] for r in read("exclusions.csv")}
    old_doi = {
        r["doi"].lower() for r in read("../paired_evidence/sources.csv") + list(sources.values())
    }
    teams = {}
    decisions = {r["group"]: r["eligibility"] for r in read("holdout/decisions.csv")}
    check(set(decisions) == {r["group"] for r in registered}, "Unclassified reservation")
    overlap = {r["group"]: r for r in read("holdout/checks.csv")}
    indexed = {r["pmcid"]: r for r in read("search_index.csv")}
    authors = {r["source"]: r for r in read("author_check.csv")}
    check(len({r["sha256"] for r in registered}) == len(registered), "Duplicate figure")
    for r in registered:
        check(r["pmcid"] not in old and r["doi"].lower() not in old_doi, r["group"])
        if files:
            data = (LOCAL / "sealed" / r["local_file"]).read_bytes()
            check(
                len(data) == int(r["bytes"]) and hashlib.sha256(data).hexdigest() == r["sha256"],
                r["local_file"],
            )
        g = r["group"]
        check(r["status"] == decisions[g] and indexed[r["pmcid"]]["prior_index"] == "0", g)
        check(overlap[g]["local_doi_or_pmc_hits"] == "0", g)
        if r["status"] == "candidate":
            check(
                not overlap[g]["prior_author"]
                and not overlap[g]["prior_parent_terms"]
                and not authors[g]["matched_other_codes"],
                g,
            )
            check(g not in teams or teams[g] == (r["pmcid"], r["team"], r["parent_class"]), g)
            teams[r["group"]] = (r["pmcid"], r["team"], r["parent_class"])
    for k in range(3):
        check(len({t[k] for t in teams.values()}) == len(teams), k)
    return dict(
        Counter(
            {
                group: status
                for group, status in set((r["group"], r["status"]) for r in registered)
            }.values()
        )
    )


def build(files=False):
    src = {r["study"]: r for r in read("development.csv")}
    traces = read("traces.csv")
    check({r["study"] for r in traces} == set(src), "Development source mismatch")
    figures = read("figures.csv")
    if files:
        for r in figures:
            data = (LOCAL / "images" / r["path"]).read_bytes()
            check(hashlib.sha256(data).hexdigest() == r["sha256"], r["path"])
    data = pairs(traces, src)
    previous = read("../paired_evidence/gaps.csv")
    for r in read("targets.csv"):
        g = [v for v in previous if v["source"] == r["source"] and int(v["old_decidable"])]
        check(
            len(g) == int(r["original_decidable_pairs"])
            and sum(int(v["multi_temp"]) for v in g) == int(r["multi_temp_recovered"]),
            r["source"],
        )
    index = read("search_index.csv")
    check(len({r["pmcid"] for r in index}) == len(index), "Duplicate PMCID")
    check(
        {k for r in index for k in r["queries"].split()} == {q["key"] for q in read("queries.csv")},
        "Search keys",
    )
    for r in read("brenda.csv"):
        check(len(set(r["shared_reference_ids"].split())) == int(r["shared"]), r["EC"])
    cov = summarize(data)
    stats = dict(
        searches=len(read("queries.csv")),
        hits=sum(int(r["hits"]) for r in read("queries.csv")),
        unique_pmcs=len(index),
        prior_index=sum(int(r["prior_index"]) for r in index),
        target_pmcs=sum("target_" in r["queries"] for r in index),
        studies=len(src),
        blocks=len({r["block"] for r in data}),
        comparisons=Counter(r["axis"] for r in data),
        reserved_groups=verify_reserve(src, files),
        brenda_common_by_ec=sum(int(r["shared"]) for r in read("brenda.csv")),
        brenda_unique_common=len(
            {x for r in read("brenda.csv") for x in r["shared_reference_ids"].split()}
        ),
    )
    for margin in (0, 2, 3, 5):
        for axes in [("T",), ("pH",), ("T", "pH")]:
            for fixed in (False, True):
                ok = [
                    r
                    for r in cov
                    if all(
                        r[f"{ax}_max_{margin}"] >= 2
                        and (not fixed or r[ax + "_control"] == "fixed")
                        for ax in axes
                    )
                ]
                stats["_".join((*axes, "fixed" if fixed else "all", str(margin)))] = len(
                    {r["pair"] for r in ok}
                )
    return {
        "paired.csv": csvstr(data),
        "coverage.csv": csvstr(cov),
        "endpoints.csv": csvstr(endpoints(data)),
        "summary.json": json.dumps(stats, sort_keys=True, indent=2) + "\n",
    }


if __name__ == "__main__":
    for name, value in build("--local" in sys.argv).items():
        if "--write" in sys.argv:
            (D / name).write_text(value, encoding="utf-8")
        else:
            check((D / name).read_text(encoding="utf-8") == value, name)
        print(name, "OK")
