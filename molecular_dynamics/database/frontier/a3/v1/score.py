"""Compare immutable forecasts with the other measurement, then solve inverse bounds."""

import argparse
import json
import tempfile
import time
from pathlib import Path

import numpy as np

from .forward import BANDS, R0, SEEDS, bounds, chain, geometry
from .predict import (
    FIT,
    HERE,
    METHODS,
    SCALES,
    by_id,
    digest,
    dump,
    predict,
    read,
    receipt,
    table,
)

HELD = HERE / "inputs/efficiency.csv"
REPORTS = ("observables.csv", "summary.csv", "bounds.csv", "witnesses.csv")


def check_receipt(out, expected):
    frozen = out / "freeze.json"
    if digest(frozen) != expected or json.loads(frozen.read_text()) != receipt(out):
        raise ValueError("Freeze verification failed")


def inverse(out, fit, held):
    base = np.concatenate([chain(seed) for seed in SEEDS])
    rows, witnesses = [], []
    for name, target in fit.items():
        for support in ("prior", "expanded"):
            frames = base
            if support == "expanded":
                frames = np.concatenate([base, *[chain(seed, target) for seed in SEEDS]])
            x, r = geometry(frames)
            for data, scale, width in [
                ("rg", R0, 1.0),
                ("joint", R0, 1.0),
                ("joint", R0, 0.5),
                ("joint", R0, 2.0),
                ("joint", 4.5, 1.0),
                ("joint", 5.5, 1.0),
                ("joint", 6.0, 1.0),
            ]:
                key = dict(id=name, support=support, channels=data, r0_nm=scale, band_scale=width)
                solution = bounds(
                    x,
                    r,
                    target,
                    None if data == "rg" else held[name],
                    tuple(b * width for b in BANDS),
                    scale,
                )
                result = dict(
                    **key,
                    n=len(x),
                    feasible=solution is not None,
                    lower=None,
                    upper=None,
                    spans_majority=None,
                )
                if solution is not None:
                    for side, (objective, w) in zip(("lower", "upper"), solution, strict=True):
                        result[side] = objective
                        for i in np.flatnonzero(w):
                            witnesses.append(dict(**key, side=side, index=i, mass=w[i]))
                    result["spans_majority"] = result["lower"] <= 0.01 and result["upper"] > 0.5
                rows.append(result)
    table(out / "bounds.csv", rows)
    table(out / "witnesses.csv", witnesses)
    return rows


def average(items, field):
    return float(np.mean([float(r[field]) for r in items]))


def compare(out, fit, held, selected):
    forecasts = read(out / "predictions.csv")
    results, summary = [], []
    for name, target in fit.items():
        for method in METHODS:
            p = [r for r in forecasts if r["id"] == name and r["method"] == method]
            if len(p) != len(SEEDS) or {int(r["seed"]) for r in p} != set(SEEDS):
                raise ValueError("Missing replicate")
            radius = float(np.sqrt(np.mean([float(row["pred_rg_nm"]) ** 2 for row in p])))
            for scale in SCALES:
                e = average(p, f"fret_{scale:g}")
                results.append(
                    dict(
                        id=name,
                        buffer=name[0],
                        method=method,
                        r0_nm=scale,
                        selected=name == selected,
                        fit_rg_nm=target,
                        pred_rg_nm=radius,
                        fit_ae_nm=abs(radius - target),
                        holdout_e=held[name],
                        pred_e=e,
                        holdout_ae=abs(e - held[name]),
                        mean_ess=average(p, "ess"),
                        estimate_tail=average(p, "tail"),
                        valid_population=False,
                        valid_time=False,
                    )
                )
    for scale in SCALES:
        for group in ("all", "D", "N"):
            baseline = {}
            for m in METHODS:
                rows = [
                    r
                    for r in results
                    if r["method"] == m and r["r0_nm"] == scale and group in ("all", r["buffer"])
                ]
                if m == "prior":
                    baseline = {r["id"]: r for r in rows}
                wins = sum(r["holdout_ae"] < baseline[r["id"]]["holdout_ae"] for r in rows)
                for r in rows:
                    base = baseline[r["id"]]
                    r["stop_case"] = (
                        r["fit_ae_nm"] < base["fit_ae_nm"] and r["holdout_ae"] > base["holdout_ae"]
                    )
                stops = sum(r["stop_case"] for r in rows)
                summary.append(
                    dict(
                        method=m,
                        buffer=group,
                        r0_nm=scale,
                        n=len(rows),
                        fit_mae_nm=average(rows, "fit_ae_nm"),
                        holdout_mae=average(rows, "holdout_ae"),
                        wins=wins,
                        stop_cases=stops,
                        worst_heldout=max(rows, key=lambda r: r["holdout_ae"])["id"],
                    )
                )
    table(out / "observables.csv", results)
    table(out / "summary.csv", summary)
    return results, summary


def score(out, expected):
    start, cpu = time.perf_counter(), time.process_time()
    check_receipt(out, expected)
    if (out / "audit.json").exists():
        raise FileExistsError("Archive already reviewed")
    fit = by_id(FIT, "rg_nm", "x_pt")
    selected = json.loads((out / "choice.json").read_text())["priority"]
    held = by_id(HELD, "efficiency", "y_pt")
    results, summary = compare(out, fit, held, selected)
    rows = inverse(out, fit, held)
    central = [r for r in rows if r["r0_nm"] == R0 and r["band_scale"] == 1]
    spans = {}
    for support in ("prior", "expanded"):
        for channel in ("rg", "joint"):
            subset = [r for r in central if r["channels"] == channel and r["support"] == support]
            spans[f"{support}_{channel}"] = dict(
                n=len(subset),
                feasible=sum(r["feasible"] for r in subset),
                spans_majority=sum(bool(r["spans_majority"]) for r in subset),
            )
    priority = {r["method"]: r["holdout_ae"] for r in results if r["selected"] and r["r0_nm"] == R0}
    dump(
        out / "score_cost.json",
        {"wall_s": time.perf_counter() - start, "cpu_s": time.process_time() - cpu},
    )
    check_receipt(out, expected)
    audit = {
        "freeze_sha256": expected,
        "holdout_sha256": digest(HELD),
        "reports": {p: digest(out / p) for p in (*REPORTS, "score_cost.json", "predict_cost.json")},
        "priority": selected,
        "priority_errors": priority,
        "intervals": spans,
        "failures": {
            r["method"]: r["stop_cases"]
            for r in summary
            if r["buffer"] == "all" and r["r0_nm"] == R0
        },
        "n_points": len(fit),
        "n_independent_proteins": None,
        "rates_allowed": False,
        "physical_population_allowed": False,
    }
    dump(out / "audit.json", audit)
    return audit


def verify(out):
    audit = json.loads((out / "audit.json").read_text())
    check_receipt(out, audit["freeze_sha256"])
    if audit["holdout_sha256"] != digest(HELD):
        raise ValueError("Different holdout")
    for key in (*REPORTS, "score_cost.json", "predict_cost.json"):
        if digest(out / key) != audit["reports"][key]:
            raise ValueError(key)
    with tempfile.TemporaryDirectory() as folder:
        new = Path(folder) / "rebuild"
        copy = score(new, predict(new))
        for key in (
            "priority",
            "intervals",
            "failures",
            "n_points",
            "rates_allowed",
            "n_independent_proteins",
            "physical_population_allowed",
        ):
            if audit[key] != copy[key]:
                raise ValueError(key)
        for m in METHODS:
            np.testing.assert_allclose(
                audit["priority_errors"][m], copy["priority_errors"][m], atol=1e-8, rtol=0
            )
        if json.loads((out / "choice.json").read_text()) != json.loads(
            (new / "choice.json").read_text()
        ):
            raise ValueError("Changed selection")
        for filename in ("predictions.csv", "distances.csv", "weights.csv", *REPORTS):
            for a, b in zip(read(out / filename), read(new / filename), strict=True):
                if a.keys() != b.keys():
                    raise ValueError(filename)
                for k, v in a.items():
                    if v != b[k] and not np.isclose(float(v), float(b[k]), rtol=0, atol=1e-8):
                        raise ValueError((filename, k))
    return audit


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    which = parser.add_mutually_exclusive_group(required=True)
    which.add_argument("--receipt")
    which.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    print(json.dumps(verify(args.out) if args.verify else score(args.out, args.receipt), indent=2))
