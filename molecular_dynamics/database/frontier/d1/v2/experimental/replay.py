"""Cross-fit 2D NMR with a 1D methyl constraint; score only frozen predictions."""

import argparse
import csv
import itertools
import json
import sys
import time
from pathlib import Path

import numpy as np

from . import model as m

THERMAL = m.HERE / "sources/thermal.csv"
AREA = m.HERE / "sources/area.csv"
METRICS = ("state_tv", "change_mae", "held_peak_mae")


def write(path, rows):
    with path.open("x", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def column(rows, name):
    return np.array([float(r[name]) for r in rows])


def area(rows, site):
    # Original raster, y=263 for zero, y=55 for six peak-area units.
    return (263 - column(rows, site)) * 6 / 208


def check_rows(rows):
    if tuple(int(r["K"]) for r in rows) != m.TEMPS:
        raise ValueError("Duplicate or misaligned temperatures")


def hashes():
    return dict(
        model=m.digest(Path(m.__file__)),
        replay=m.digest(Path(__file__)),
        thermal=m.digest(THERMAL),
        area=m.digest(AREA),
        protocol=m.PROTOCOL,
    )


def freeze(out):
    thermal, peaks = m.read(THERMAL), m.read(AREA)
    check_rows(thermal)
    check_rows(peaks)
    rows, costs = [], []
    for i, k in enumerate(m.TEMPS):
        train_thermal = thermal[:i] + thermal[i + 1 :]
        train_peaks = peaks[:i] + peaks[i + 1 :]
        t = column(train_thermal, "K")
        dg = column(train_thermal, "nmr_kcal_mol")
        signal = area(train_peaks, "Ile79_HD1_y")
        for seed in m.SEEDS:
            for arm in m.ARMS:
                wall, cpu = time.perf_counter(), time.process_time()
                beta = m.fit(t, dg, signal, seed, arm)
                p = m.sigmoid(m.design(k) @ beta)
                ref = m.sigmoid(m.design(t) @ beta).mean()
                tag = dict(held_K=k, seed=seed, arm=arm)
                rows.append(
                    dict(
                        **tag,
                        train_K=t.astype(int).tolist(),
                        beta=beta.tolist(),
                        folded=p,
                        change=p - ref,
                        relative_area=p / ref,
                    )
                )
                costs.append(
                    dict(**tag, wall_s=time.perf_counter() - wall, cpu_s=time.process_time() - cpu)
                )
    write(out / "predictions.csv", rows)
    write(out / "weights.csv", [r for r in rows if r["arm"] == "weights"])
    write(out / "fits.csv", costs)
    manifest = dict(
        **hashes(),
        predictions=m.digest(out / "predictions.csv"),
        weights=m.digest(out / "weights.csv"),
        python=sys.version,
        numpy=np.__version__,
        steps=m.STEPS,
        seeds=m.SEEDS,
    )
    (out / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")


def score(out):
    manifest = json.loads((out / "manifest.json").read_text())
    pred = out / "predictions.csv"
    if any(manifest[k] != v for k, v in hashes().items()) or manifest["predictions"] != m.digest(
        pred
    ):
        raise ValueError("Frozen replay mismatch")
    predictions = m.read(pred)
    if manifest["weights"] != m.digest(out / "weights.csv") or [
        r for r in predictions if r["arm"] == "weights"
    ] != m.read(out / "weights.csv"):
        raise ValueError("Standalone weights mismatch")
    tags = [(int(r["held_K"]), int(r["seed"]), r["arm"]) for r in predictions]
    if tags != list(itertools.product(m.TEMPS, m.SEEDS, m.ARMS)):
        raise ValueError("Incomplete paired replay")
    thermal, peaks = m.read(THERMAL), m.read(AREA)
    t = column(thermal, "K")
    dg = column(thermal, "nmr_kcal_mol")
    pm = column(thermal, "nmr_pm")
    actual = m.sigmoid(dg / (m.R * t))
    independent = area(peaks, "Ile93_HD2_y")
    # The 2022 fluorescence protocol is excluded from every fit; quantify incompatibility.
    foreign = m.sigmoid(column(thermal, "fluor_kcal_mol") / (m.R * t))
    targets = []
    for i, k in enumerate(m.TEMPS):
        targets.append(
            dict(
                K=k,
                nmr_proxy=actual[i],
                nmr_low=m.sigmoid((dg[i] - pm[i]) / (m.R * k)),
                nmr_high=m.sigmoid((dg[i] + pm[i]) / (m.R * k)),
                nmr_fig6=thermal[i]["fig6"],
                fluorescence_proxy=foreign[i],
                protocol_gap=abs(actual[i] - foreign[i]),
                change=actual[i] - np.delete(actual, i).mean(),
                held_peak=independent[i] / np.delete(independent, i).mean(),
                # Shift all seen y coordinates by up to two pixels in opposing directions.
                peak_low=(independent[i] - 12 / 208)
                / (np.delete(independent, i).mean() + 12 / 208),
                peak_high=(independent[i] + 12 / 208)
                / (np.delete(independent, i).mean() - 12 / 208),
            )
        )
    rows = []
    for r in predictions:
        k = int(r["held_K"])
        if set(json.loads(r["train_K"])) != set(m.TEMPS) - {k}:
            raise ValueError("Held temperature in training")
        a = targets[m.TEMPS.index(k)]
        p = float(r["folded"])
        rows.append(
            dict(
                held_K=k,
                seed=int(r["seed"]),
                arm=r["arm"],
                state_tv=abs(p - a["nmr_proxy"]),
                change_mae=abs(float(r["change"]) - a["change"]),
                held_peak_mae=abs(float(r["relative_area"]) - a["held_peak"]),
                signed_bias=p - a["nmr_proxy"],
                inside_reported=int(a["nmr_low"] <= p <= a["nmr_high"]),
            )
        )
    return targets, rows


def summarize(rows):
    """Exact empirical paired resampling of temperature blocks, after seed averaging."""
    index = np.array(list(itertools.product(range(5), repeat=5)))
    summary = []
    for metric in METRICS:
        values = {
            a: np.array(
                [
                    np.mean([r[metric] for r in rows if r["arm"] == a and r["held_K"] == t])
                    for t in m.TEMPS
                ]
            )
            for a in m.ARMS
        }
        for arm, v in values.items():
            diff = v - values["weights"]
            lo, hi = np.quantile(diff[index].mean(1), [0.025, 0.975])
            summary.append(
                dict(
                    metric=metric,
                    arm=arm,
                    mean=v.mean(),
                    worst_K=m.TEMPS[v.argmax()],
                    worst=v.max(),
                    delta_vs_weights=diff.mean(),
                    low=lo,
                    high=hi,
                    wins=int((diff < 0).sum()),
                )
            )
    return summary


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("mode", choices=["run", "verify"])
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    out = args.out
    costs = []
    if args.mode == "run":
        out.mkdir(parents=True, exist_ok=False)
        wall, cpu = time.perf_counter(), time.process_time()
        freeze(out)
        costs.append(
            dict(stage="freeze", wall_s=time.perf_counter() - wall, cpu_s=time.process_time() - cpu)
        )
    wall, cpu = time.perf_counter(), time.process_time()
    targets, rows = score(out)
    tables = {"targets": targets, "scores": rows, "summary": summarize(rows)}
    costs.append(
        dict(stage="score", wall_s=time.perf_counter() - wall, cpu_s=time.process_time() - cpu)
    )
    if args.mode == "run":
        tables["costs"] = costs
    for name, table in tables.items():
        path = out / (name + ".csv")
        if args.mode == "run":
            write(path, table)
        else:
            for actual, saved in zip(table, m.read(path), strict=True):
                for k, v in actual.items():
                    if isinstance(v, (float, np.floating)):
                        np.testing.assert_allclose(float(saved[k]), v, atol=1e-12, rtol=1e-11)
                    elif str(v) != saved[k]:
                        raise ValueError("Score mismatch")
    print(args.mode, len(rows), "paired experimental predictions")


if __name__ == "__main__":
    main()
