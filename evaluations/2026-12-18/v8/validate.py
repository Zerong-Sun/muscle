"""Fixed-coefficient evaluation. Groups are nested within papers; never split by row."""

import csv
import json
import math
from collections import defaultdict
from itertools import product
from pathlib import Path
from statistics import mean

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parents[2] / "properties/sources"
PARAM = json.loads((HERE / "frozen.json").read_text())


def read(path):
    with (SOURCE / path).open() as fp:
        return list(csv.DictReader(fp))


def save(name, rows):
    with (HERE / name).open("w", newline="") as fp:
        w = csv.DictWriter(fp, fieldnames=list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def group(rows, *keys):
    groups = defaultdict(list)
    for r in rows:
        groups[tuple(r[k] for k in keys)].append(r)
    return groups


def heat_cases():
    for (panel,), rows in group(read("v8_external/thermal.csv"), "panel").items():
        (ref,) = [r for r in rows if r["reference"] == "1"]
        for r in rows:
            if r["reference"] == "1" or r["status"] not in ("primary", "delta_only"):
                continue
            assert all(r[k] == ref[k] for k in ["pmcid", "tm_method", "temperature_c", "status"])
            x = (
                float(r["reported_delta_c"])
                if r["status"] == "delta_only"
                else float(r["tm_c"]) - float(ref["tm_c"])
            )
            y = math.log(float(r["half_min"]) / float(ref["half_min"]))
            yield dict(
                task="thermal" if r["status"] == "primary" else "thermal_delta_only",
                pmcid=r["pmcid"],
                block=panel,
                series=r["material"],
                x=x,
                y=y,
                time_ratio="",
                start="",
                early="",
                late="",
                locator=ref["locator"] + " | " + r["locator"],
                quality=r["status"],
                lower_early="",
                upper_early="",
                lower_late="",
                upper_late="",
            )


def choose(times):
    pos = sorted(t for t in times if t > 0)
    return next(((t, 2 * t) for t in pos if 2 * t in pos), None)


def history(task, pm, block, series, points, quality, baseline=True, unequal=False):
    # Times in hours unless the identity is an enzyme panel (minutes).
    assert len({p[0] for p in points}) == len(points)
    values = {t: (value, low, high, loc) for t, value, low, high, loc in points}
    chosen = choose(values)
    if not chosen:
        if not unequal:
            return
        pos = sorted(t for t in values if t > 0)
        if len(pos) < 2:
            return
        chosen = pos[0], pos[-1]
        task += "_other_time"
    t, u = chosen
    a, b = values[t], values[u]
    zero = values[0] if baseline else (100, 100, 100, "reported relative to initial")
    assert zero[1] > 0
    # Range for the errors accounts for a common uncertain denominator in both values.
    yield dict(
        task=task,
        pmcid=pm,
        block=block,
        series=series,
        x=100 * a[0] / zero[0],
        y=100 * b[0] / zero[0],
        time_ratio=u / t,
        start=zero[0],
        early=t,
        late=u,
        locator=" | ".join([zero[3], a[3], b[3]]),
        quality=quality,
        lower_early=100 * a[1] / zero[2],
        upper_early=100 * a[2] / zero[1],
        lower_late=100 * b[1] / zero[2],
        upper_late=100 * b[2] / zero[1],
    )


def point(time, value, loc, error=0):
    v = float(value)
    return float(time), v, v - float(error), v + float(error), loc


def histories():
    for (pm, m, s), rs in group(
        read("v8_external/binding.csv"), "pmcid", "material", "series"
    ).items():
        pts = [
            point(24 * float(r["time_day"]), r["value_pct"], r["locator"])
            for r in rs
            if r["quality"] == "reported"
        ]
        yield from history("competitive_elisa", pm, m, s, pts, "reported", unequal=True)
    for (pm, m, s), rs in group(read("v8_chem/facs.csv"), "pmcid", "material", "ph").items():
        pts = [
            (
                float(r["hours"]),
                float(r["estimate_pct"]),
                float(r["low_pct"]),
                float(r["high_pct"]),
                r["locator"],
            )
            for r in rs
        ]
        yield from history("cell_binding_graph", pm, m, s, pts, "digitized", unequal=True)
    for (pm, m, s), rs in group(
        read("v8_enz/timepoints.csv"), "pmcid", "material", "series"
    ).items():
        pts = [
            point(r["time_min"], r["residual_pct"], r["locator"])
            for r in rs
            if r["quality"] == "reported" and r["relation"] == "="
        ]
        yield from history("enzyme", pm, m, s, pts, "reported", baseline=False, unequal=True)
    for (pm, m, s), rs in group(
        read("v8_enz/graph_points.csv"), "pmcid", "material", "series"
    ).items():
        pts = [
            point(r["time_min"], r["residual_pct"], r["locator"], r["readout_3px_pp"])
            for r in rs
            if r["quality"] == "graph_estimate"
        ]
        yield from history("enzyme_graph", pm, m, s, pts, "digitized", baseline=False)
    for (pm, m, s), rs in group(read("v8_form/monomer.csv"), "pmcid", "material", "arm").items():
        pts = [
            point(r["hour"], r["sec_monomer_pct"], r["locator"])
            for r in rs
            if r["quality"] == "reported"
        ]
        yield from history("monomer", pm, m, s, pts, "reported", unequal=True)
    for (pm, m, s), rs in group(
        read("v8_chem/extra_binding.csv"), "pmcid", "material", "series"
    ).items():
        rs = [r for r in rs if r["time_h"] and r["quality"] == "digitized"]
        if not rs:
            continue
        pts = [
            (
                float(r["time_h"]),
                float(r["estimate_pct"]),
                float(r["low_pct"]),
                float(r["high_pct"]),
                r["locator"],
            )
            for r in rs
        ]
        yield from history("binding_graph", pm, m, s, pts, "digitized", unequal=True)


def models(task, ratio):
    if task.startswith("thermal"):
        for m, v in PARAM["thermal"].items():
            yield m, (0, v) if m.startswith("tm_") else (v, 0)
    else:
        history = PARAM["history"]
        yield "carry", (0, 1)
        yield "mean", (history["mean"], 0)
        yield "fixed_increment", (history["increment"], 1)
        yield "extrapolate", (100 * (1 - ratio), ratio)
        yield "early_only", (history["intercept"], history["slope"])


def predictions(rows):
    for r in rows:
        assert r["pmcid"] not in PARAM["training_papers"]
        for model, (a, b) in models(r["task"], r["time_ratio"]):
            pred = a + b * r["x"]
            err = abs(pred - r["y"])
            lo = hi = err
            if r["quality"] == "digitized":
                # Conservatively enclose the shared-denominator possibilities by a rectangle.
                diffs = [
                    a + b * x - y
                    for x, y in product(
                        [r["lower_early"], r["upper_early"]], [r["lower_late"], r["upper_late"]]
                    )
                ]
                lo = 0 if min(diffs) <= 0 <= max(diffs) else min(map(abs, diffs))
                hi = max(map(abs, diffs))
            yield dict(
                task=r["task"],
                pmcid=r["pmcid"],
                block=r["block"],
                series=r["series"],
                model=model,
                observed=r["y"],
                predicted=pred,
                error=err,
                error_low=lo,
                error_high=hi,
            )


def summarize(rows):
    scores = []
    by_paper = []
    for (task, model), g in group(rows, "task", "model").items():
        paper = []
        for (pm,), rr in group(g, "pmcid").items():
            vals = {
                k: mean(mean(r[k] for r in b) for b in group(rr, "block").values())
                for k in ("error", "error_low", "error_high")
            }
            paper.append(dict(task=task, model=model, pmcid=pm, n=len(rr), **vals))
        by_paper.extend(paper)
        stats = {k: mean(r[k] for r in paper) for k in ("error", "error_low", "error_high")}
        scores.append(
            dict(
                task=task,
                model=model,
                cases=len(g),
                papers=len(paper),
                unit="ln_ratio" if task.startswith("thermal") else "pp",
                **stats,
            )
        )
    return scores, by_paper


def sensitivity(by_paper):
    out = []
    for (task,), rs in group(by_paper, "task").items():
        if task not in ("thermal", "binding_graph", "enzyme_graph"):
            continue
        by = group(rs, "pmcid")
        for (pm,) in by:
            rest = [i for i in rs if i["pmcid"] != pm]
            scores = {m: mean(y["error"] for y in g) for (m,), g in group(rest, "model").items()}
            for baseline, model in (
                [("mean", "tm_median"), ("no_change", "tm_median")]
                if task == "thermal"
                else [("carry", "fixed_increment")]
            ):
                out.append(
                    dict(
                        task=task,
                        dropped=pm,
                        baseline=baseline,
                        model=model,
                        gain=scores[baseline] - scores[model],
                    )
                )
    return out


if __name__ == "__main__":
    cases = [*heat_cases(), *histories()]
    preds = list(predictions(cases))
    results, paper = summarize(preds)
    for name, data in [
        ("cases", cases),
        ("predictions", preds),
        ("scores", results),
        ("by_paper", paper),
        ("sensitivity", sensitivity(paper)),
    ]:
        save(name + ".csv", data)
    for (task,), g in group(results, "task").items():
        print(task, g[0]["cases"], g[0]["papers"], {r["model"]: round(r["error"], 3) for r in g})
