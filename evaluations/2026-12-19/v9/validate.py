"""Reproduce the pre-specified retrospective audit. No estimation from this batch."""

import csv
import hashlib
import json
import math
import re
from collections import defaultdict
from pathlib import Path
from statistics import mean, median
from xml.etree import ElementTree as ET

HERE = Path(__file__).resolve().parent
SRC = HERE.parents[2] / "properties/sources"
FROZEN = HERE.parents[1] / "2026-12-18/v8/frozen.json"
assert (
    hashlib.sha256(FROZEN.read_bytes()).hexdigest()
    == "3b68147986bf3ec233132e8d1783dd7a0dbf08203ac64bb7854e0a628e1dba1e"
)
PARAM = json.loads(FROZEN.read_text())
SLOPE = "tm_median"


def read(p):
    with (SRC / p).open() as fp:
        return list(csv.DictReader(fp))


def save(p, rows):
    with (HERE / p).open("w", newline="") as fp:
        w = csv.DictWriter(fp, fieldnames=list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def groups(rows, key):
    out = defaultdict(list)
    for r in rows:
        out[r[key]].append(r)
    return out


def pairs(records):
    out = []
    for block, rows in groups(records, "panel").items():
        (base,) = [r for r in rows if int(r["reference"])]
        for r in rows:
            if r is base:
                continue
            for k in ["pmcid", "temperature_c", "tm_method", "half_unit"]:
                assert r[k] == base[k]
            assert base["status"] == r["status"] or r["status"] in {
                "duration_extrapolated",
                "text_conflict",
            }
            x = round(float(r["tm_c"]) - float(base["tm_c"]), 9)
            ratio = float(r["half_min"]) / float(base["half_min"])
            out.append(
                dict(
                    pmcid=r["pmcid"],
                    block=block,
                    series=r["material"],
                    status=r["status"],
                    x=x,
                    y=math.log(ratio),
                    ratio=ratio,
                    direction=direction(ratio - 1),
                    near=int(0.9 <= ratio <= 1.1),
                )
            )
    return out


def direction(value):
    return "shorter" if value < 0 else "longer" if value > 0 else "unchanged"


def estimate(x, model):
    return PARAM["thermal"][model] * (x if model.startswith("tm_") else 1)


def predictions(rows):
    return [
        dict(
            pmcid=c["pmcid"],
            block=c["block"],
            series=c["series"],
            model=m,
            predicted=(z := estimate(c["x"], m)),
            observed=c["y"],
            error=abs(z - c["y"]),
            correct=int(direction(z) == c["direction"]),
        )
        for c in rows
        for m in PARAM["thermal"]
    ]


def macro(rows, metric):
    return mean(
        mean(mean(r[metric] for r in panel) for panel in groups(study, "block").values())
        for study in groups(rows, "pmcid").values()
    )


def score(label, cases):
    rows = predictions(cases)
    return [
        dict(
            task=label,
            model=m,
            papers=len(groups(cases, "pmcid")),
            panels=len(groups(cases, "block")),
            n=len(data),
            correct=sum(i["correct"] for i in data),
            macro_accuracy=macro(data, "correct"),
            error=macro(data, "error"),
        )
        for m, data in groups(rows, "model").items()
    ]


def contrast(label, cases):
    rows = {r["model"]: r for r in score("thermal", cases)}
    main = rows[SLOPE]
    return dict(
        subset=label,
        papers=main["papers"],
        n=main["n"],
        shorter=sum(c["direction"] == "shorter" for c in cases),
        near=sum(c["near"] for c in cases),
        correct=main["correct"],
        **{m: r["error"] for m, r in rows.items()},
        improvement_vs_mean=rows["mean"]["error"] - main["error"],
        improvement_vs_zero=rows["no_change"]["error"] - main["error"],
    )


def pairing(main):
    # Exploratory. Expected MAE over all within-panel permutations by linearity.
    agg = []
    for block, cases in groups(main, "block").items():
        if len(cases) < 2:
            continue
        observed = mean(abs(estimate(c["x"], SLOPE) - c["y"]) for c in cases)
        random = mean(abs(estimate(c["x"], SLOPE) - d["y"]) for c in cases for d in cases)
        agg.append(
            dict(
                pmcid=cases[0]["pmcid"],
                block=block,
                n=len(cases),
                observed=observed,
                permuted=random,
                gain=random - observed,
            )
        )
    return agg


def overlap(main):
    batches = ["v6_literature", "v8_external", "v9_external"]
    publications = [r for b in batches for r in read(b + "/papers.csv")]
    for k in ("pmcid", "pmid", "doi", "title"):
        assert len({re.sub(r"\W", "", p[k].casefold()) for p in publications}) == len(publications)
    blocked = {p["pmcid"] for p in publications if p["partition"] == "reserved"}
    paths = {
        r["pmcid"]: r["local_file"]
        for b in batches
        for r in read(b + "/documents.csv")
        if r["kind"] == "article" and r["pmcid"] not in blocked
    }
    training = set(PARAM["training_papers"])
    previous = {r["pmcid"] for r in read("v9_selection/sample.csv") if r["phase"] == "v8"}
    current = set(groups(main, "pmcid"))
    assert not current & (training | previous | blocked)

    def names(pm):
        return {
            tuple(
                re.sub(r"\W", "", node.findtext(key).casefold())
                for key in ["surname", "given-names"]
            )
            for node in ET.parse(paths[pm]).findall(
                "./front/article-meta/contrib-group/contrib/name"
            )
            if node.findtext("surname") and node.findtext("given-names")
        }

    a = {p: names(p) for p in current | previous | training}
    return [
        dict(
            pmcid=p,
            compared_to=k,
            n_names=len(a[p]),
            matches="|".join(sorted(q for q in peers if a[q] & a[p])),
        )
        for p in sorted(current)
        for k, peers in [("training", training), ("previous", previous), ("current", current - {p})]
    ]


def repeated_measurements(main):
    # Aggregates only. Reuse of the same material is verified from the table locators.
    result = []
    for pm, study in groups(main, "pmcid").items():
        sub = []
        for _, rows in groups(study, "series").items():
            if len(rows) < 2:
                continue
            assert len({r["x"] for r in rows}) == 1
            ys = [r["y"] for r in rows]
            mid = median(ys)
            sub.append((len(ys), max(ys) - min(ys), mean(abs(y - mid) for y in ys)))
        if sub:
            result.append(
                dict(
                    pmcid=pm,
                    materials=len(sub),
                    measurements=sum(n for n, _, _ in sub),
                    min_log_span=min(s for _, s, _ in sub),
                    max_log_span=max(s for _, s, _ in sub),
                    constant_mae_floor=mean(f for _, _, f in sub),
                )
            )
    return result


def phases(main):
    old = [
        r for r in read("../../evaluations/2026-12-18/v8/by_paper.csv") if r["task"] == "thermal"
    ]
    assert len(old) == 45 and not set(groups(old, "pmcid")) & set(groups(main, "pmcid"))
    summary = []
    for m, rows in groups(old, "model").items():
        prev = [float(r["error"]) for r in rows]
        new = [
            r["error"]
            for study in groups(main, "pmcid").values()
            for r in score("thermal", study)
            if r["model"] == m
        ]
        summary.append(
            dict(
                model=m,
                v8_papers=len(prev),
                v9_papers=len(new),
                v8=mean(prev),
                v9=mean(new),
                pooled_paper_mae=mean(prev + new),
            )
        )
    return summary


def run():
    all_cases = pairs(read("v9_external/thermal.csv"))
    main = [r for r in all_cases if r["status"] == "primary"]
    save("phases.csv", phases(main))
    save("repeated.csv", repeated_measurements(main))
    overlaps = overlap(main)
    save("overlap.csv", overlaps)
    save("cases.csv", main)
    save("excluded.csv", [r for r in all_cases if r["status"] != "primary"])
    save("predictions.csv", predictions(main))
    scores = score("thermal", main)
    for name in ["shorter", "unchanged", "longer", "near"]:
        scores += score(
            name,
            [r for r in main if r["near"]]
            if name == "near"
            else [r for r in main if r["direction"] == name],
        )
    for name in ["assay_context", "duration_extrapolated", "method_conflict"]:
        scores += score(name, [r for r in all_cases if r["status"] == name])
    # Record the effect of each eligibility check. Conflicts are never scored.
    scores += score(
        "include_extrapolations",
        [c for c in all_cases if c["status"] in {"primary", "duration_extrapolated"}],
    )
    save("scores.csv", scores)
    studies = groups(main, "pmcid")
    save("by_paper.csv", [contrast(p, data) for p, data in studies.items()])
    exclusions = {p: {p} for p in studies}
    exclusions["shared_parent"] = {"PMC6479498", "PMC8081293"}
    exclusions["all_shorter_sources"] = {c["pmcid"] for c in main if c["direction"] == "shorter"}
    exclusions["unclear_signal_or_resolution"] = {"PMC13261307", "PMC9399683"}
    exclusions["construction_or_cross_tables"] = {"PMC5033358", "PMC7568399"}
    exclusions["unambiguous_caption"] = {"PMC8339078"}
    exclusions["all_author_matches"] = {r["pmcid"] for r in overlaps if r["matches"]}
    save(
        "sensitivity.csv",
        [
            contrast(k, [c for c in main if c["pmcid"] not in omit])
            for k, omit in exclusions.items()
        ],
    )
    control = pairing(main)
    save("pairing.csv", control)
    print("Pairing", macro(control, "observed"), macro(control, "permuted"))
    print(contrast("thermal", main))


if __name__ == "__main__":
    run()
