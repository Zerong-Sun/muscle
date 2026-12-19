"""Ancillary sensitivity checks, separated from the main comparisons."""

import math
import re
from collections import Counter
from statistics import mean

from benchmark import HERE, MODEL, S, aggregate, estimate, group, read, save


def cell(locator):
    prefix = locator.split(" | ")[0]
    table, row, col, alternate = re.search(r"Table (\d+) r(\d+) c(\d+)(?:/(\d+))?", prefix).groups()
    return table, row, alternate or col


def matched_inputs():
    endpoints = [
        r
        for r in read(HERE / "endpoints.csv")
        if r["axis"] == "temperature" and r["low_origin"] != "none" and r["high_origin"] != "none"
    ]
    historical = group(read(HERE / "cases.csv"), "pmcid")
    errors = {
        (r["case_id"], r["model"]): float(r["error"])
        for r in read(HERE / "predictions.csv")
        if r["scheme"] == "source"
    }
    result = []
    for r in endpoints:

        def match(temp, loc, value, paper=r["pmcid"]):
            (hit,) = [
                s
                for s in historical[paper]
                if float(s["temperature_c"]) == float(temp) and cell(s["locator"]) == cell(loc)
            ]
            assert math.isclose(float(hit["y"]), float(value), abs_tol=1e-8)
            return hit

        low = match(r["low"], r["start"], r["x"])
        high = match(r["high"], r["end"], r["y"])
        assert low["x"] == high["x"]
        result.append(
            dict(
                pmcid=r["pmcid"],
                low_id=low["case_id"],
                high_id=high["case_id"],
                persistence=abs(float(r["y"]) - float(r["x"])),
                **{
                    m: errors[high["case_id"], m]
                    for m in ["median", "tm_median", "linear_lad", MODEL]
                },
            )
        )
    save("common", result)
    print(
        "matched",
        len(result),
        {
            m: mean(mean(r[m] for r in data) for data in group(result, "pmcid").values())
            for m in list(result[0])[3:]
        },
    )


def sensitivity():
    recent = read(S / "v10_external/thermal.csv")
    (fold,) = [r for r in read(HERE / "folds.csv") if r["scheme"] == "new"]
    pars = {m: float(fold[m]) for m in list(fold)[6:]}
    preds = []
    for scheme in [
        "primary",
        "alternate_fluorescence",
        "with_curve_conflict",
        "include_long",
        "omit_10165151",
        "omit_6995580",
    ]:
        for panel, rows in group(recent, "panel").items():
            (ref,) = [r for r in rows if r["reference"] == "1"]
            if scheme == "omit_" + ref["pmcid"][3:]:
                continue
            if ref["status"] != "primary" and scheme != "with_curve_conflict":
                continue
            for r in rows:
                if r == ref:
                    continue
                if r["status"] == "beyond_window" and scheme != "include_long":
                    continue
                tm = (
                    "alternate_trp_c"
                    if scheme == "alternate_fluorescence" and r["alternate_trp_c"]
                    else "tm_c"
                )
                x = float(r[tm]) - float(ref[tm])
                y = math.log(float(r["half_min"]) / float(ref["half_min"]))
                for m, pred in estimate(pars, x).items():
                    preds.append(
                        dict(
                            scheme=scheme,
                            model=m,
                            pmcid=r["pmcid"],
                            panel=panel,
                            source=r["pmcid"],
                            error=abs(pred - y),
                            correct=int(pred * y > 0),
                        )
                    )
    scores, _ = aggregate(preds)
    save("checks", scores)


def directions():
    predictions = read(HERE / "predictions.csv")
    near = {r["case_id"] for r in read(HERE / "cases.csv") if r["near"] == "1"}
    data = []
    for scheme in ["source", "new"]:
        part = [r for r in predictions if r["scheme"] == scheme and r["model"] == MODEL]
        for label, rule in [
            ("shorter", lambda r: float(r["observed"]) < 0),
            ("longer", lambda r: float(r["observed"]) > 0),
            ("small", lambda r: r["case_id"] in near),
        ]:
            rows = [r for r in part if rule(r)]
            counts = Counter(r["pmcid"] for r in rows)
            data.append(
                dict(
                    scheme=scheme,
                    stratum=label,
                    n=len(rows),
                    papers=len(counts),
                    max_per_paper=max(counts.values(), default=0),
                    correct=sum(int(r["correct"]) for r in rows),
                    mae=mean(float(r["error"]) for r in rows) if rows else "",
                    zero=mean(abs(float(r["observed"])) for r in rows) if rows else "",
                )
            )
    save("directions", data)


if __name__ == "__main__":
    sensitivity()
    directions()
    matched_inputs()
