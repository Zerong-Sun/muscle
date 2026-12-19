"""Retrospective assessment. No use of the legacy validation/test labels or reserved articles."""

import csv
import json
from collections import defaultdict
from itertools import combinations
from math import log
from pathlib import Path
from statistics import mean, median

import numpy as np

from properties.multienvironment import auxiliary, ridge

HERE = Path(__file__).resolve().parent
SRC = Path("properties/sources")


def load(name):
    with (SRC / name).open() as fp:
        return list(csv.DictReader(fp))


def save(name, rows):
    with (HERE / name).open("w", newline="") as fp:
        w = csv.DictWriter(fp, fieldnames=list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def group(rows, k):
    result = defaultdict(list)
    for row in rows:
        result[row[k]].append(row)
    return result


def record(out, task, fold, case, truth, preds, panel="single", pmcid="", unit="pp"):
    for name, estimate in preds.items():
        assert np.isfinite(estimate) and np.isfinite(truth)
        out.append(
            dict(
                task=task,
                pmcid=pmcid,
                fold=fold,
                panel=panel,
                case=case,
                model=name,
                observed=round(float(truth), 9),
                predicted=round(float(estimate), 9),
                error=round(float(abs(truth - estimate)), 9),
                unit=unit,
            )
        )


def summarize(out):
    results = []
    for task, rr in group(out, "task").items():
        for m, rs in group(rr, "model").items():
            errors = {
                f: mean(mean(r["error"] for r in panel) for panel in group(fold, "panel").values())
                for f, fold in group(rs, "fold").items()
            }
            results.append(
                dict(
                    task=task,
                    model=m,
                    n_cases=len(rs),
                    n_folds=len(errors),
                    mae=round(mean(errors.values()), 6),
                    unit=rs[0]["unit"],
                    fold_mae=json.dumps(
                        {k: round(v, 6) for k, v in errors.items()}, sort_keys=True
                    ),
                )
            )
    return results


def thermal_pairs():
    data = load("v7_enz/thermal.csv") + load("v7_history/thermal.csv")
    pairs = []
    for pid, rr in group(data, "panel").items():
        ok = [
            r
            for r in rr
            if r["status"] == "paired" and r["temperature_c"] and float(r["half_life_min"]) > 0
        ]
        reference = [r for r in ok if r["reference"] == "1"]
        if not reference:
            continue
        assert len(reference) == 1 and len({i["pmcid"] for i in ok}) == 1
        ref = reference[0]
        for row in ok:
            if row == ref:
                continue
            assert (
                row["temperature_c"] == ref["temperature_c"]
                and ref["tm_method"] == row["tm_method"]
            )
            pairs.append(
                dict(
                    pmcid=row["pmcid"],
                    panel=pid,
                    material=row["material"],
                    delta_tm=float(row["tm_c"]) - float(ref["tm_c"]),
                    log_ratio=log(float(row["half_life_min"]) / float(ref["half_life_min"])),
                    locator=row["locator"],
                    ref_locator=ref["locator"],
                )
            )
    return pairs


def heat_eval(pairs, out, task="thermal", families=False):
    def strain(r):
        if not families:
            return r["pmcid"]
        return {
            "PMC3907472": "xylanase",
            "PMC6659274": "xylanase",
            "PMC11618197": "xylanase",
            "PMC4347658": "endoglucanase",
            "PMC9105970": "amylase",
        }.get(r["pmcid"], "lipase")

    stats = {}
    for study, rows in group(pairs, "pmcid").items():
        panels = group(rows, "panel")

        def avg(fn, groups=panels):
            return mean(mean(fn(r) for r in a) for a in groups.values())

        stats[study] = (
            avg(lambda r: r["log_ratio"]),
            avg(lambda r: r["delta_tm"] * r["log_ratio"]),
            avg(lambda r: r["delta_tm"] ** 2),
            strain(rows[0]),
        )
    for row in pairs:
        # Additional constant comparator for absolute error, same nested weights as the metric.
        weighted = []
        for cohort in group([a for a in pairs if strain(a) != strain(row)], "pmcid").values():
            panels = group(cohort, "panel")
            for panel in panels.values():
                weighted.extend((a["log_ratio"], 1 / (len(panels) * len(panel))) for a in panel)
        threshold = sum(w for v, w in weighted) / 2
        cum = 0
        for value, weight in sorted(weighted):
            center = value
            cum += weight
            if cum >= threshold - 1e-10:
                break
        train = [v for v in stats.values() if v[3] != strain(row)]
        avg = mean(x[0] for x in train)
        slope = sum(x[1] for x in train) / sum(x[2] for x in train)
        med = median(x[1] / x[2] for x in train if x[2] > 0)
        x = row["delta_tm"]
        record(
            out,
            task,
            row["pmcid"],
            row["material"],
            row["log_ratio"],
            dict(no_change=0, mean=avg, median=center, tm_linear=slope * x, tm_median=med * x),
            row["panel"],
            row["pmcid"],
            "ln_ratio",
        )


def ph_eval(out):
    matched = []
    for name, arms in group(load("v7_form/ph_thermal.csv"), "material").items():
        a, b = sorted([r for r in arms if r["ph"] in ("5.5", "6.5")], key=lambda r: r["ph"])
        assert a["buffer"] == b["buffer"] == "Histidine"
        if not a["tm1_c"] or not b["tm1_c"]:
            continue
        matched.append(
            (
                name,
                a["format"],
                float(a["tm1_c"]),
                float(a["pi"]),
                float(b["tm1_c"]) - float(a["tm1_c"]),
                set(c + ":" + a[c] for c in ("fab", "vhh") if a[c]),
            )
        )
    X = np.array([v[2:4] for v in matched])
    y = np.array([v[4] for v in matched])
    formats = np.array([v[1] for v in matched])
    remaining = {}
    for f in sorted(set(formats)):
        mask = formats == f
        shared = set.union(*(r[5] for i, r in enumerate(matched) if mask[i]))
        remaining[str(f)] = sum(not mask[i] and not (r[5] & shared) for i, r in enumerate(matched))
        for i in np.where(mask)[0]:
            estimates = {}
            for n, k in [("source_tm", 1), ("source_tm_pi", 2)]:
                estimates[n] = ridge(X[~mask, :k], y[~mask], X[i : i + 1, :k])[0]
            record(
                out,
                "ph",
                f,
                matched[i][0],
                y[i],
                dict(no_change=0, mean=y[~mask].mean(), **estimates),
                pmcid="PMC12407640",
                unit="°C",
            )
    return remaining


def antibody_data(remove_pyro=False):
    readings = group(load("v7_chem/readouts.csv"), "arm_id")
    spr = []
    elisa = []
    for a in load("v7_chem/arms.csv"):
        if a["role"] != "treated":
            continue
        r = readings[a["arm_id"]]

        def val(code, measures=r):
            (v,) = [i for i in measures if i["endpoint"] == code]
            assert v["relation"] == "=" and v["unit"] == "%"
            return float(v["magnitude"])

        if a["pmcid"] == "PMC11225922":
            assert a["temperature_c"] == "40" and a["quality"] == "reported"
            chem = [
                i
                for i in r
                if i["domain"] == "chemical"
                and not (remove_pyro and i["endpoint"] == "pyroglutamate")
            ]
            assert chem and all(i["relation"] == "=" and i["unit"] == "%" for i in chem)
            spr.append(
                (
                    a["material"],
                    float(a["ph"]),
                    float(a["duration_h"]) / 168,
                    max(float(i["magnitude"]) for i in chem),
                    val("aggregate"),
                    val("spr_relative_activity"),
                )
            )
        if a["pmcid"] in ("PMC9025134", "PMC11435379") and a["condition"] in [
            "heat40",
            "heat60",
            "ft1",
            "shake24",
            "light24",
        ]:
            elisa.append((a["pmcid"], a["condition"], val("sec_monomer"), val("elisa_binding")))
    assert len(spr) == 14 and len(elisa) == 10
    return spr, sorted(elisa)


def aux_estimates(x, lab, train, test, material):
    y = lab[:, 2]
    predictions = dict(
        constant100=np.full(sum(test), 100.0),
        mean=np.full(sum(test), y[train].mean()),
        conditions=ridge(x[train], y[train], x[test]),
    )
    for name, aux in [("chemical", [0]), ("sec", [1]), ("both", [0, 1]), ("binding_control", [2])]:
        predictions["aux_" + name] = auxiliary(x, lab, train, test, material, aux)
    # Nearest nominal pH/time with fixed scale of 1 pH unit and 1 week.
    predictions["nearest"] = np.array(
        [
            y[train][d == min(d)].mean()
            for d in (np.sum((x[train] - z) ** 2, axis=1) for z in x[test])
        ]
    )
    return predictions


def spr_eval(rows, out, task="spr"):
    material = np.array([r[0] for r in rows])
    x = np.array([r[1:3] for r in rows])
    lab = np.array([r[3:] for r in rows])
    for held in sorted(set(material)):
        test = material == held
        train = ~test
        models = aux_estimates(x, lab, train, test, material)
        sentinel = lab.copy()
        sentinel[test, :] = -9999
        again = aux_estimates(x, sentinel, train, test, material)
        for m in models:
            np.testing.assert_array_equal(models[m], again[m])
        measured = np.column_stack([x, lab[:, 0]])
        models["post_assay_chemical"] = ridge(measured[train], lab[train, 2], measured[test])
        for i, j in enumerate(np.where(test)[0]):
            label = f"pH {x[j, 0]:g}, week {x[j, 1]:g}"
            preds = {m: values[i] for m, values in models.items()}
            record(out, task, held, label, lab[j, 2], preds, pmcid="PMC11225922")
            if task == "spr" and np.any(np.all(x[train] == x[j], axis=1)):
                record(out, "spr_exact", held, label, lab[j, 2], preds, pmcid="PMC11225922")


def prior_eval(spr, out):
    # Information available before the forecast, never using later assays as inputs.
    readings = group(load("v7_chem/readouts.csv"), "arm_id")
    series = defaultdict(list)
    for material, ph, week, _, _, y in spr:
        series[material, ph].append((week, y))
    initial = []
    measured = []
    late = []
    for a in load("v7_chem/arms.csv"):
        if a["pmcid"] != "PMC11225922" or a["role"] != "reference":
            continue
        assert a["duration_h"] == "0"
        m, ph = a["material"], float(a["ph"])
        assays = readings[a["arm_id"]]
        (sec,) = [r for r in assays if r["endpoint"] == "aggregate"]
        chem = [r for r in assays if r["domain"] == "chemical"]
        assert all(r["relation"] == "=" and r["unit"] == "%" for r in [sec, *chem])
        (w1, y1), (w2, y2) = sorted(series.pop((m, ph)))
        assert 0 < w1 < w2
        late.append((m, y2, ph, w2, y1, w1))
        for week, y in ((w1, y1), (w2, y2)):
            row = (m, y, ph, week, float(sec["magnitude"]))
            initial.append(row)
            if chem:
                measured.append((*row, max(float(r["magnitude"]) for r in chem)))
    assert not series and (len(initial), len(measured), len(late)) == (14, 12, 7)
    for task, rows in [
        ("spr_initial", initial),
        ("spr_initial_matched", measured),
        ("spr_late", late),
    ]:
        material = np.array([r[0] for r in rows])
        y = np.array([r[1] for r in rows])
        x = np.array([r[2:] for r in rows])
        for held in sorted(set(material)):
            test = material == held
            train = ~test
            models = dict(mean=np.full(sum(test), y[train].mean()))
            specs = {"conditions": [0, 1]}
            if task == "spr_late":
                specs["with_early"] = [0, 1, 2]
                # Post hoc checks against simpler ways of using a previous observation.
                specs["early_only"] = [2]
                changes = y[train] - x[train, 2]
                models["mean_increment"] = x[test, 2] + changes.mean()
                models["carry_early"] = x[test, 2]
                models["extrapolate"] = 100 + (x[test, 2] - 100) * x[test, 1] / x[test, 3]
            else:
                specs["initial_sec"] = [0, 1, 2]
                if task == "spr_initial_matched":
                    specs["initial_chemical"] = [0, 1, 3]
            for name, cols in specs.items():
                models[name] = ridge(x[train][:, cols], y[train], x[test][:, cols])
            for i, j in enumerate(np.where(test)[0]):
                label = f"pH {x[j, 0]:g}, week {x[j, 1]:g}"
                record(
                    out,
                    task,
                    held,
                    label,
                    y[j],
                    {m: v[i] for m, v in models.items()},
                    pmcid="PMC11225922",
                )


def elisa_eval(rows, out):
    study = np.array([r[0] for r in rows])
    x = np.array([[r[2]] for r in rows])
    y = np.array([r[3] for r in rows])
    for pm in sorted(set(study)):
        test = study == pm
        train = ~test
        assert [r[1] for r in rows if r[0] == pm] == [r[1] for r in rows if r[0] != pm]
        prediction = ridge(x[train], y[train], x[test])
        for i, j in enumerate(np.where(test)[0]):
            record(
                out,
                "elisa",
                pm,
                rows[j][1],
                y[j],
                dict(
                    constant100=100,
                    mean=y[train].mean(),
                    nominal_matched=y[train][i],
                    post_assay_sec=prediction[i],
                ),
                pmcid=pm,
            )


def light_eval(out):
    rows = load("v7_form/light.csv")
    T = np.array([float(r["temperature_c"]) for r in rows])
    y = np.array([float(r["monomer_loss_pct"]) for r in rows])
    assert (
        len(
            {
                tuple(r[k] for k in ("temperature_c", "light", "tween80", "silicone_oil"))
                for r in rows
            }
        )
        == 100
    )
    x = np.array(
        [
            [
                float(r["temperature_c"]),
                float(r["tween80"]),
                float(r["silicone_oil"]),
                *[int(r["light"] == light) for light in ("AMBER", "BLUE", "GREEN", "RED")],
            ]
            for r in rows
        ]
    )
    for t in sorted(set(T)):
        test = T == t
        train = ~test
        centered = x - x[train].mean(0)
        z = np.column_stack(
            [x, *[centered[:, i] * centered[:, j] for i, j in combinations(range(7), 2) if i < 3]]
        )
        estimates = dict(mean=np.full(sum(test), y[train].mean()))
        for m, v in [("temp", x[:, :1]), ("additive", x), ("interactions", z)]:
            estimates[m] = ridge(v[train], y[train], v[test])
        for i, j in enumerate(np.where(test)[0]):
            record(
                out,
                "light",
                str(t),
                rows[j]["run"],
                y[j],
                {m: v[i] for m, v in estimates.items()},
                pmcid="PMC12505263",
            )


def order_audit():
    pairs = defaultdict(dict)
    for r in load("v6_literature/physics.csv"):
        if "_then_" in r["order"]:
            pairs[r["sample_ph"], r["metric"], r["unit"]][r["order"]] = float(r["mean"])
    return [
        dict(
            pmcid="PMC9689503",
            ph=ph,
            metric=m,
            unit=u,
            **v,
            abs_gap=round(abs(v["DHP_then_thermal"] - v["thermal_then_DHP"]), 6),
            min_endpoint_mae=round(abs(v["DHP_then_thermal"] - v["thermal_then_DHP"]) / 2, 6),
            same_stage_ph=ph == "7",
        )
        for (ph, m, u), v in pairs.items()
    ]


def run():
    pairs = thermal_pairs()
    out = []
    heat_eval(pairs, out)
    heat_eval(pairs, out, "thermal_family", True)
    remaining = ph_eval(out)
    spr, elisa = antibody_data()
    spr_eval(spr, out)
    spr_eval(antibody_data(True)[0], out, "spr_no_pyro")
    prior_eval(spr, out)
    elisa_eval(elisa, out)
    light_eval(out)
    summary = summarize(out)
    minus = []
    for p in sorted({i["pmcid"] for i in pairs}):
        reduced = []
        heat_eval([i for i in pairs if i["pmcid"] != p], reduced)
        minus.extend(dict(dropped=p, **r) for r in summarize(reduced))
    return out, summary, minus, remaining


def uncertainty(rows):
    """Descriptive paired fold resampling only. Refitting sensitivity is separate."""
    rng = np.random.default_rng(20261218)
    out = []
    for scenario in ("thermal", "thermal_family"):
        data = {r["model"]: json.loads(r["fold_mae"]) for r in rows if r["task"] == scenario}
        for baseline in ["no_change", "mean", "median"]:
            for model in ["tm_linear", "tm_median"]:
                errors = np.array(
                    [data[baseline][f] - data[model][f] for f in sorted(data[baseline])]
                )
                means = rng.choice(errors, size=(20000, len(errors)), replace=True).mean(1)
                a, b = np.quantile(means, [0.025, 0.975])
                out.append(
                    dict(
                        task=scenario,
                        baseline=baseline,
                        model=model,
                        wins=int((errors > 0).sum()),
                        folds=len(errors),
                        mean_gain=round(errors.mean(), 6),
                        low=round(a, 6),
                        high=round(b, 6),
                    )
                )
    return out


if __name__ == "__main__":
    out, summary, minus, remaining = run()
    save("predictions.csv", out)
    save("scores.csv", summary)
    save("uncertainty.csv", uncertainty(summary))
    save("remove_one.csv", minus)
    save("order.csv", order_audit())
    (HERE / "module_overlap.json").write_text(json.dumps(remaining, indent=2) + "\n")
    for r in summary:
        print(*list(r.values())[:5])
    print(remaining)
