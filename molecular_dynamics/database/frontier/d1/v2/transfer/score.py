"""Score only frozen tensors. Never read trainable parameters or open HDF5."""

import sys
from pathlib import Path
import json
from time import perf_counter, process_time
from itertools import product

import numpy as np

from ...v1 import score, panel
from ....internal import assess

METRICS = score.METRICS
AUX = (
    "valid_fraction",
    "recall",
    "false_positive",
    "worst_site_nm",
    "pass_all",
    "interval_coverage",
    "interval_width_nm",
)
KEYS = (*METRICS, *AUX, "seconds")
SEEDS = panel.SEEDS


def unpack(x, a, refs):
    i, j, d, masks, geom, obs = assess._setup(a, x, refs)
    g = assess._observables(geom, np.full(len(x), 1 / len(x)))
    return [g, *obs], masks


def response(a, x, y, low, high):
    # Paired temperature response with identical seeds. No subtraction of two MAEs.
    left, masks = unpack(x, a, low)
    right, _ = unpack(y, a, high)
    delta = [
        {k: r[k] - l[k] for k in ("occ", "rmsf", "center")}
        for r, l in zip(right, left, strict=True)
    ]
    return np.array(
        [
            [
                *[abs(delta[0]["occ"] - r["occ"])[masks[g]].mean() for g in ("native", "near_new")],
                abs(delta[0]["rmsf"] - r["rmsf"]).mean(),
                abs(delta[0]["center"] - r["center"]),
            ]
            for r in delta[1:]
        ]
    )


def references(out, d, temp):
    rows = []
    for i in (1, 2):
        p = out / d / f"{temp}_{i}.npz"
        meta = json.loads(p.with_suffix(".json").read_text())
        if (
            panel.sha(p) != meta["sha256"]
            or meta["temperature_K"] != temp
            or meta["seed"] != 31900 + i
            or meta["name"] != d
            or meta["role"] != "evaluation_only"
            or meta["steps"] != 5000
            or meta["saved_ps"] != 0.2
            or meta["dt_ps"] != 0.002
            or meta["force_field"] != "ff14SB"
        ):
            raise ValueError("invalid reference")
        rows.append(np.load(p)["xyz"])
    return np.stack(rows)


def gather(out, dest):
    rows, external, domain_costs = [], [], []
    primary = {}
    for d in panel.read(out / "input/split.csv"):
        domain = d["domain"]
        for name in ["prep", "320_1", "320_2", "348_1", "348_2"]:
            meta = json.loads((out / domain / (name + ".json")).read_text())
            domain_costs.append(
                dict(
                    domain=domain,
                    op=name,
                    **{
                        k: meta[k]
                        for k in [
                            "seed",
                            "temperature_K",
                            "steps",
                            "init_s",
                            "wall_s",
                            "cpu_s",
                            "role",
                            "sha256",
                        ]
                    },
                )
            )
    panel.table(dest / "simulation.csv", domain_costs)
    with (
        np.load(out / "input/prepared.npz") as starts,
        np.load(out / "long/heldout.npz") as archive,
    ):
        for mode in ("start", "sequence"):
            f = out / mode
            frozen = json.loads((f / "freeze.json").read_text())
            panel.check(f, frozen["files"])
            if (
                frozen["fit"] != panel.sha(out / "fit/freeze.json")
                or frozen["sequences"] != panel.sha(out / "input/sequences.json")
                or frozen["prepared"]
                != (panel.sha(out / "input/prepared.npz") if mode == "start" else None)
            ):
                raise ValueError("input freeze")
            jobs = panel.read(out / "fit/jobs.csv")
            panel.check(
                out / "fit",
                {
                    "jobs.csv": json.loads((out / "fit/freeze.json").read_text())["files"][
                        "jobs.csv"
                    ]
                },
            )
            with np.load(f / "predictions.npz") as pred:
                if set(pred.files) != {r["key"] for r in panel.read(f / "jobs.csv")}:
                    raise ValueError("coverage")
                for d in starts.files:
                    a = starts[d]
                    ref = {t: references(out, d, t) for t in (320, 348)}
                    for job in jobs:
                        label = job["label"]
                        if mode == "sequence" and label not in panel.ARMS:
                            continue
                        seed = int(job["seed"])
                        cost = float(job["acquisition_s"])
                        xs = {t: pred[f"{d}__{t}__{job['job']}"].astype(float) for t in (320, 348)}
                        for cond, x, temp in [
                            ("320", xs[320], 320),
                            ("348", xs[348], 348),
                            ("invariant", xs[320], 348),
                        ]:
                            values, floor, extra, _ = score.measure(a, x, ref[temp])
                            block = np.column_stack(
                                (values, np.tile([extra[k] for k in AUX] + [cost], (2, 1)))
                            )
                            primary[mode, cond, label, d, seed] = block
                            rows.extend(
                                dict(
                                    domain=d,
                                    mode=mode,
                                    condition=cond,
                                    label=label,
                                    seed=seed,
                                    reference=i + 1,
                                    **dict(zip(KEYS, b, strict=True)),
                                    **{
                                        "floor_" + m: v for m, v in zip(METRICS, floor, strict=True)
                                    },
                                )
                                for i, b in enumerate(block)
                            )
                        for cond, right in [("response", xs[348]), ("zero_response", xs[320])]:
                            primary[mode, cond, label, d, seed] = response(
                                a, xs[320], right, ref[320], ref[348]
                            )
                        if mode == "start" and label in panel.ARMS:
                            for t in (320, 348, 379, 413, 450):
                                x = pred[f"{d}__{t}__{job['job']}"].astype(float)
                                obs, masks = unpack(
                                    x, archive[d + "_initial"], archive[f"{d}_{t}"].astype(float)
                                )
                                for i, o in enumerate(obs[1:]):
                                    err = assess._compare(obs[0], o, masks)
                                    external.append(
                                        dict(
                                            domain=d,
                                            label=label,
                                            temperature_K=t,
                                            seed=seed,
                                            replica=i,
                                            **{k: err[k] for k in METRICS},
                                        )
                                    )
            if mode == "start":
                for row in jobs:
                    p = float(row["probability"])
                    if p:
                        for cond, d in product(
                            ("320", "348", "invariant", "response", "zero_response"), starts.files
                        ):
                            key = mode, cond, row["arm"] + "-matched", d, int(row["seed"])
                            v = primary[mode, cond, row["label"], d, int(row["seed"])]
                            primary[key] = primary.get(key, 0) + p * v
    panel.table(dest / "scores.csv", rows)
    panel.table(dest / "long.csv", external)
    return primary


def summary(out, dest):
    dest.mkdir()
    data = gather(out, dest)
    split = panel.read(out / "input/split.csv")
    groups = {
        axis: [r["domain"] for r in split if r["axis"] == axis] for axis in ("family", "topology")
    }
    groups["all"] = [r["domain"] for r in split]
    groups.update({d: [d] for d in groups["all"]})
    results, by_seed, comparisons, returns = [], [], [], []
    for axis, domains in groups.items():
        # One root per family. Seeds, reference IDs and temperatures paired across methods.
        boot = score.draws({d: dict(test=[d]) for d in domains})
        for mode in ("start", "sequence"):
            labels = list(panel.ARMS)
            if mode == "start":
                labels += ["G1-first"] + [
                    g + s for g in panel.ARMS[1:] for s in ("-matched", "-cap")
                ]
            means, sims = {}, {}
            for cond, label in product(
                ("320", "348", "invariant", "response", "zero_response"), labels
            ):
                arr = np.array([[data[mode, cond, label, d, s] for s in SEEDS] for d in domains])
                count = arr.shape[-1]
                mean = arr.mean((0, 1, 2))
                draws = boot @ arr.reshape(-1, count)
                means[cond, label] = mean
                sims[cond, label] = draws
                lo, hi = np.quantile(draws, [0.025, 0.975], axis=0)
                tag = dict(axis=axis, mode=mode, condition=cond, label=label)
                for k, key in enumerate(KEYS[:count]):
                    results.append(dict(**tag, metric=key, mean=mean[k], lo95=lo[k], hi95=hi[k]))
                for i, s in enumerate(SEEDS):
                    by_seed.append(
                        dict(
                            **tag,
                            seed=s,
                            **dict(zip(METRICS, arr[:, i, :, :4].mean((0, 1)), strict=True)),
                        )
                    )
            pairs = [("G1", "G0"), ("G2", "G1"), ("G2", "G5-raw")]
            if mode == "start":
                pairs += [("G2" + s, "G1" + s) for s in ("-matched", "-cap")]
            for cond in ("320", "348", "response"):
                specs = [(c, cond, b) for c, b in pairs]
                if cond != "320":
                    specs.extend(
                        (l, "invariant" if cond == "348" else "zero_response", l)
                        for l in panel.ARMS
                    )
                for cand, basecond, base in specs:
                    a, b = (cond, cand), (basecond, base)
                    diff = means[a] - means[b]
                    l, h, u = np.quantile(
                        sims[a][:, :4] - sims[b][:, :4], [0.025, 0.975, 0.9875], axis=0
                    )
                    valid = diff[4] if len(diff) > 4 else None
                    passed = (u <= 0).all() and (u < 0).any() and (valid is None or valid >= -1e-12)
                    for j, m in enumerate(METRICS):
                        comparisons.append(
                            dict(
                                axis=axis,
                                mode=mode,
                                condition=cond,
                                candidate=cand,
                                base_condition=basecond,
                                baseline=base,
                                metric=m,
                                delta=diff[j],
                                lo95=l[j],
                                hi95=h[j],
                                simultaneous_upper95=u[j],
                                valid_delta=valid,
                                pass_all=int(passed),
                            )
                        )
                if mode == "start":
                    for label, baseline, kind in [
                        ("G1-first", "G0", "initial"),
                        ("G1", "G1-first", "add"),
                        ("G2", "G1-first", "add"),
                        ("G5-raw", "G1-first", "add"),
                        ("G1-matched", "G1-first", "add"),
                        ("G2-matched", "G1-first", "add"),
                        ("G2-matched", "G1-matched", "replace"),
                    ]:
                        a, b = (cond, label), (cond, baseline)
                        cost = means["320", label][-1]
                        extra = cost - means["320", baseline][-1]
                        if kind == "replace":
                            if abs(extra) > 1e-9:
                                raise ValueError("budget mismatch")
                            extra = cost
                        if extra <= 0:
                            raise ValueError("nonpositive denominator")
                        gain = (means[b][:4] - means[a][:4]) / extra
                        lo, hi = np.quantile(
                            (sims[b][:, :4] - sims[a][:, :4]) / extra, [0.025, 0.975], axis=0
                        )
                        for j, m in enumerate(METRICS):
                            returns.append(
                                dict(
                                    axis=axis,
                                    condition=cond,
                                    label=label,
                                    baseline=baseline,
                                    kind=kind,
                                    metric=m,
                                    total_s=cost,
                                    denominator_s=extra,
                                    gain_per_s=gain[j],
                                    lo95=lo[j],
                                    hi95=hi[j],
                                )
                            )
    for name, rows in [
        ("ablation", results),
        ("seeds", by_seed),
        ("paired", comparisons),
        ("return", returns),
    ]:
        panel.table(dest / (name + ".csv"), rows)


if __name__ == "__main__":
    out = Path(sys.argv[1])
    t, c = perf_counter(), process_time()
    dest = out / "results"
    summary(out, dest)
    panel.dump(
        out / "receipt.json",
        dict(
            wall_s=perf_counter() - t,
            cpu_s=process_time() - c,
            code=panel.sha(Path(__file__)),
            files={p.name: panel.sha(p) for p in sorted(dest.iterdir())},
        ),
    )
