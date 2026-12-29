"""CPU-only E1/K01 audit. No OpenMM imports, scratch paths or device access."""

import argparse
import csv
import gzip
import json
from collections import Counter, defaultdict
from datetime import datetime
from hashlib import sha256
from itertools import permutations
from pathlib import Path
from zipfile import ZipFile

import numpy as np
from capture import HERE, MD, PLAN, events, write

ARCHIVE = HERE / "results/2026-12-29/E1/K01"
SNAP = ARCHIVE / "evidence"
BASE = MD / "gpu/diagnosis/results"
V13, V16 = BASE / "v13", BASE / "v16"
KERNELS = {
    "neighbor": "findBlockBounds computeSortKeys sortBoxData "
    "findBlocksWithInteractions sortShortList",
    "direct": "computeNonbonded",
    "sort": "findAtomGridIndex locateTiles assignElementsToBuckets computeBucketPositions "
    "computeRange copyDataToBuckets sortBuckets",
    "spread": "gridSpreadCharge bccSpread",
    "finish": "finishSpreadCharge bccFinish",
    "fft": "VkFFT_main",
    "mesh": "bccMix gridEvaluateEnergy reciprocalConvolution",
    "gather": "gridInterpolateForce bccGather",
    "constraints": "applySettleToPositions applySettleToVelocities "
    "applyShakeToVelocities applyShakeToPositions",
    "energy_query": "reduceEnergy timeShiftVelocities computeKineticEnergy",
    "verlet": "integrateVerletPart1 integrateVerletPart2",
}


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def groups(rows, *keys):
    batches = defaultdict(list)
    for r in rows:
        batches[tuple(r[k] for k in keys)].append(r)
    return batches


def interval(values, op):
    """Pointwise percentile interval by seed, not by frame or kernel."""
    a = np.asarray(values)
    if len(a) < 4:
        return "", ""
    idx = np.random.default_rng(12029).integers(len(a), size=(20000, len(a)))
    return np.percentile(op(a[idx], axis=1), [2.5, 97.5])


def profile():
    records = []
    props = json.loads((SNAP / "bcc_device.json").read_text())
    num, den = props["timebase"]

    def emit(batch, case, arm, seed, n, ticks, calls, gap):
        # Extra queries (and possible neighbor overflow retries) count as work.
        extra = calls["computeNonbonded"] - n - n // 250
        assert extra in (0, 1)
        assert calls["computeKineticEnergy"] == n // 250
        assert calls["integrateVerletPart1"] == calls["integrateVerletPart2"] == n
        assert calls["gridSpreadCharge"] + calls["bccSpread"] == calls["computeNonbonded"]
        assert calls["gridInterpolateForce"] + calls["bccGather"] == calls["computeNonbonded"]
        assert ticks["VkFFT_main"] > 0 and min(ticks.values()) >= 0
        factor = num / den / 1000 / n
        row = dict(batch=batch, case=case, arm=arm, seed=seed, steps=n, extra=extra)
        left = dict(ticks)
        for group, names in KERNELS.items():
            row[group + "_us"] = sum(left.pop(k, 0) for k in names.split()) * factor
        row.update(
            other_us=sum(left.values()) * factor,
            all_us=sum(ticks.values()) * factor,
            uncovered_us=gap * factor if gap is not None else "",
        )
        records.append(row)

    raw = MD / "gpu/results/v1"
    for folder in (raw, V13, V16):
        assert json.loads((folder / "system.json").read_text())["timebase"] == [num, den]
    m = json.loads((raw / "events_rebuild.json").read_text())
    assert m["props"] == props["props"] and m["interval"] == 250
    with gzip.open(raw / "events_rebuild.log.gz", "rt") as src:
        emit("v1", "v", "rebuild", m["seed"], m["steps"], *events(src))
    for path, arms in (
        (V13 / "traces.zip", {"V12_split": "V13", "B-normal_split": "V13Q"}),
        (V16 / "events.zip", {"repeat/events_V14": "V14", "repeat/events_large": "V16"}),
    ):
        with ZipFile(path) as z:
            for name, arm in arms.items():
                tag = ("events_" if path.parent == V13 else "") + name
                m = json.loads(z.read(tag + ".json"))
                assert m["props"] == props["props"] and m["interval"] == 250
                emit(
                    path.parent.name,
                    "v",
                    arm,
                    m["seed"],
                    m["steps"],
                    *events(z.read(tag + ".log").decode().splitlines()),
                )
    with gzip.open(SNAP / "bcc_events.csv.gz", "rt") as f:
        batches = groups(csv.DictReader(f), "block", "arm")
    assert len(batches) == 6
    for (block, arm), rows in batches.items():
        t, c = Counter(), Counter()
        for r in rows:
            t[r["kernel"]] += int(r["ticks"])
            c[r["kernel"]] += 1
        emit("bcc", "v", arm, 18601 + int(block), 250, t, c, None)
    by_tag = groups(read(SNAP / "v17_kernels.csv"), "tag")
    for r in read(SNAP / "v17_runs.csv"):
        if r["phase"] != "probe":
            continue
        entries = by_tag.pop((r["tag"],))
        t, c = [Counter({e["kernel"]: int(e[key]) for e in entries}) for key in ("ticks", "calls")]
        assert len(entries) == len(c)
        assert c["sortBuckets"] == c["findAtomGridIndex"] * (1 + (r["arm"] == "linear"))
        emit("v17", r["case"], r["arm"], r["seed"], int(r["steps"]), t, c, int(r["gap_ticks"]))
    assert not by_tag and len(records) == 43
    return records


def load_samples():
    def series(path, key):
        return [(datetime.fromisoformat(r["time"]).timestamp(), float(r[key])) for r in read(path)]

    gpu = series(SNAP / "gpu_util.csv", "device_pct")
    cpu = series(SNAP / "load.csv", "all_process_cpu_percent")
    observations = []
    for r in read(SNAP / "v17_runs.csv"):
        end = datetime.fromisoformat(r["timer_mtime"]).timestamp()
        start = end - float(r["wall_s"])
        row = dict(tag=r["tag"], timer_mtime=r["timer_mtime"])
        for name, seq in (("gpu", gpu), ("cpu", cpu)):
            sample = [v for t, v in seq if start <= t <= end]
            row[name + "_n"] = len(sample)
            row[name + "_median_pct"] = np.median(sample) if sample else ""
        observations.append(row)
    return observations


def time_studies():
    pairs, results = [], []

    def compare(batch, case, baseline, arm, data, expected):
        series = []
        for (seed,), rows in groups(data, "seed").items():
            by_arm = {r["arm"]: r for r in rows}
            assert len(rows) == len(by_arm)
            a, b = by_arm[baseline], by_arm[arm]
            assert a["steps"] == b["steps"]
            assert a["order"] != b["order"]
            x, y = float(a["wall_s"]), float(b["wall_s"])
            u, v = float(a["loop_s"]), float(b["loop_s"])
            assert 0 < u < x and 0 < v < y
            # The launcher was stopped while the child completed this job.
            paused = batch == "v17_sustained" and case == "w" and seed == "17412"
            pair = dict(
                batch=batch,
                case=case,
                steps=a["steps"],
                baseline=baseline,
                arm=arm,
                seed=seed,
                first=int(int(b["order"]) < int(a["order"])),
                base_s=x,
                time_s=y,
                paired_pct=100 * (y / x - 1),
                base_loop_s=u,
                loop_s=v,
                valid_wall=int(not paused),
            )
            pairs.append(pair)
            series.append(pair)
        assert len(series) == expected
        valid = [r for r in series if r["valid_wall"]]
        d = np.array([r["paired_pct"] for r in valid])
        lo, hi = interval(d, np.median)
        results.append(
            dict(
                batch=batch,
                case=case,
                steps=series[0]["steps"],
                baseline=baseline,
                arm=arm,
                n=len(d),
                first=sum(p["first"] for p in valid),
                base_s=np.median([p["base_s"] for p in valid]),
                time_s=np.median([p["time_s"] for p in valid]),
                paired_pct=np.median(d),
                low95=lo,
                high95=hi,
                wins=sum(d < 0),
                min_pct=min(d),
                max_pct=max(d),
            )
        )

    for path, base, arm, size in (
        (V13 / "confirm.csv", "stock", "V12_split", 10),
        (V13 / "confirm.csv", "V12_split", "B-normal_split", 10),
        (V16 / "sustained.csv", "V14", "large", 10),
    ):
        compare(
            path.parent.name + "_" + path.stem,
            "v",
            base,
            arm,
            [r for r in read(path) if int(r["round"]) >= 0],
            size,
        )
    for (phase,), rows in groups(read(SNAP / "bcc_runs.csv"), "phase").items():
        if phase == "profile":
            continue
        for block in groups(rows, "seed").values():
            for row in block:
                # The source CSV groups by arm in compare, reconstruct actual order.
                order = ["stock", "cube", "rect-full", "rect", "v16", "thin", "rect-fast", "v17"]
                if phase == "compare":
                    i = (order if row["i"] == "0" else order[::-1]).index(row["arm"])
                elif phase == "pair":
                    i = int((row["arm"] == "rect") != (int(row["i"]) in (1, 2, 5)))
                elif phase == "confirm":
                    seq = list(permutations(["v16", "rect", "cube"]))[int(row["i"])]
                    i = seq.index(row["arm"])
                row["order"] = i
        arms = {
            "confirm": ["rect", "cube"],
            "compare": ["stock", "rect", "rect-full", "rect-fast", "cube", "thin", "v17"],
            "pair": ["rect"],
        }
        for arm in arms[phase]:
            compare("bcc_" + phase, "v", "v16", arm, rows, 2 if phase == "compare" else 6)
    runs = read(SNAP / "v17_runs.csv")
    assert len(runs) == 272
    for (phase, case), rows in groups(runs, "phase", "case").items():
        if phase != "probe":
            compare("v17_" + phase, case, "ctrl", "linear", rows, PLAN[phase][1])
    assert len(pairs) == 182 and sum(1 - p["valid_wall"] for p in pairs) == 1
    return pairs, results


def accuracy():
    rows = []

    def add(batch, case, arm, seeds, df, force, de):
        df, force, de = map(np.asarray, (df, force, de))
        assert min(force) > 0 and np.all(np.isfinite(df + force + de))
        per_seed = []
        for seed in np.unique(seeds):
            pick = np.asarray(seeds) == seed
            per_seed.append(np.linalg.norm(df[pick]) / np.linalg.norm(force[pick]))
        lo, hi = interval(per_seed, np.mean)
        rows.append(
            dict(
                batch=batch,
                case=case,
                arm=arm,
                n=len(df),
                seeds=len(per_seed),
                pooled_rel_F=np.linalg.norm(df) / np.linalg.norm(force),
                worst_rel_F=max(df / force),
                mean_seed_rel_F=np.mean(per_seed),
                mean_low95=lo,
                mean_high95=hi,
                sd_dE=np.std(de),
                max_abs_dE=max(abs(de)),
            )
        )

    with np.load(V13 / "reference.npz") as ref:
        for a in ("stock", "V12_split", "B-normal_split"):
            with np.load(V13 / f"frame_{a}.npz") as arm:
                df = arm["F"][9:] - ref["tight_F"][9:]
                add(
                    "v13_late",
                    "v",
                    a,
                    [202] * 10,
                    np.linalg.norm(df, axis=(1, 2)),
                    np.linalg.norm(ref["tight_F"][9:], axis=(1, 2)),
                    arm["E"][9:] - ref["tight_E"][9:],
                )
    frames = read(SNAP / "bcc_frames.csv")
    for (part, arm), subset in groups(frames, "dataset", "arm").items():
        assert len(subset) == (24 if part == "try" else 10)
        add(
            "bcc_" + part,
            "v",
            arm,
            [int(r["seed"]) for r in subset],
            *[[float(r[k]) for r in subset] for k in ("norm_df", "norm_ref", "dE")],
        )
    with np.load(V16 / "truth.npz") as ref, np.load(V16 / "eval_large.npz") as arm:
        base = np.linalg.norm(arm["F"] - ref["F"]) / np.linalg.norm(ref["F"])
        assert np.isclose(
            next(r["pooled_rel_F"] for r in rows if r["batch"] == "bcc_try" and r["arm"] == "v16"),
            base,
            rtol=1e-10,
            atol=0,
        )
    seeds = [int(r["seed"]) for r in frames if r["dataset"] == "try" and r["arm"] == "v16"]
    for (arm,), subset in groups(read(SNAP / "loop_frames.csv"), "arm").items():
        assert [int(r["frame"]) for r in subset] == list(range(24))
        add(
            "loop",
            "v",
            arm,
            seeds,
            *[[float(r[k]) for r in subset] for k in ("norm_df_ref", "norm_ref", "dE_ref")],
        )
    for (case,), subset in groups(read(SNAP / "v17_frames.csv"), "case").items():
        assert all(r["ctrl_F"] == r["linear_F"] for r in subset)
        assert len(subset) == (28 if case == "v" else 8)
        for arm in ("ctrl", "linear"):
            add(
                "v17_grid2",
                case,
                arm,
                [int(r["seed"]) for r in subset],
                *[
                    [float(r[k]) for r in subset]
                    for k in ("norm_df", "norm_ref", "linear_dE" if arm == "linear" else "dE")
                ],
            )
    return rows


def drift():
    rows, hashes = [], {}
    for case, arm, folder, pattern, n in (
        ("v", "stock", MD / "gpu/results/v1", "ns_stock_{s}.csv", 2),
        ("v", "V13", V13, "long_V12_split_{s}.csv", 5),
        ("v", "V13Q", V13, "long_B-normal_split_{s}.csv", 5),
        ("v", "V16", V16, "ns_{s}_large_large_{s}.csv", 12),
        ("w", "ctrl", SNAP, "ns_w_ctrl_{s}.csv", 1),
        ("w", "linear", SNAP, "ns_w_linear_{s}.csv", 1),
    ):
        for seed in range(101, 101 * (n + 1), 101):
            stream = read(folder / pattern.format(s=seed))
            ps = np.array([float(r["ps"]) for r in stream])
            e = np.array([float(r["total" if arm == "stock" else "total_kJ_mol"]) for r in stream])
            assert np.array_equal(ps, np.arange(2001) * 0.5) and np.isfinite(e).all()
            t = (ps - ps.mean()) * 0.001
            slope = np.dot(t, e - e.mean()) / np.dot(t, t)
            peak, same = "", ""
            if arm != "stock":
                peak = max(float(r["max_constraint_nm"]) for r in stream)
                ids = [r["xv_sha256"] for r in stream]
                hashes[arm, seed] = ids
                if arm == "linear" or (arm == "V16" and seed <= 505):
                    ref = hashes["ctrl" if case == "w" else "V13", seed]
                    same = int(np.count_nonzero(np.asarray(ids) == np.asarray(ref)))
            rows.append(
                dict(
                    case=case,
                    arm=arm,
                    seed=seed,
                    samples=len(e),
                    slope_kJ_mol_ns=slope,
                    abs_slope=abs(slope),
                    max_constraint_nm=peak,
                    matching_xv=same,
                )
            )
    return rows


def drift_summary(rows):
    out = []
    for (case, arm), group in groups(rows, "case", "arm").items():
        values = [r["abs_slope"] for r in group]
        lo, hi = interval(values, np.mean)
        out.append(
            dict(
                case=case,
                arm=arm,
                n=len(values),
                mean_abs_slope=np.mean(values),
                low95=lo,
                high95=hi,
                min_abs=min(values),
                max_abs=max(values),
            )
        )
    return out


def segments():
    rows = []
    records = [r for r in read(SNAP / "loop_segments.csv") if int(r["block"]) >= 2]
    for (block,), sub in groups(records, "block").items():
        assert len(sub) == 5 and sorted(int(r["slot"]) for r in sub) == list(range(5))
        secs = {r["arm"]: float(r["elapsed_s"]) for r in sub}
        assert len(secs) == 5 and min(secs.values()) > 0
        rows.append(
            dict(
                block=block,
                v16_s=secs["v16"],
                loop_s=secs["loop"],
                change_pct=100 * (secs["loop"] / secs["v16"] - 1),
            )
        )
    assert len(rows) == 10
    return rows


def generate():
    pairs, summary = time_studies()
    traces = drift()
    return {
        "profile": profile(),
        "pairs": pairs,
        "time": summary,
        "load": load_samples(),
        "accuracy": accuracy(),
        "drift": traces,
        "drift_summary": drift_summary(traces),
        "segments": segments(),
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument(
        "--write", type=Path, help="write to a new directory instead of checking the archive"
    )
    dest = cli.parse_args().write
    if not __debug__:
        raise RuntimeError("Run without Python optimization")
    if dest:
        dest.mkdir(parents=True, exist_ok=False)
    else:
        for line in (ARCHIVE / "SHA256SUMS").read_text().splitlines():
            value, path = line.split("  ", 1)
            assert sha256((ARCHIVE / path).read_bytes()).hexdigest() == value, path
    for stem, rows in generate().items():
        if dest:
            write(dest / (stem + ".csv"), rows)
        else:
            expected = read(ARCHIVE / (stem + ".csv"))
            assert len(rows) == len(expected), stem
            for i, row in enumerate(rows):
                ref = expected[i]
                assert row.keys() == ref.keys()
                for key, value in row.items():
                    if isinstance(value, (float, np.floating)):
                        assert np.isclose(value, float(ref[key]), atol=1e-11, rtol=1e-10), (
                            stem,
                            key,
                        )
                    else:
                        assert str(value) == ref[key], (stem, key)
        print(stem, len(rows), "rows")
