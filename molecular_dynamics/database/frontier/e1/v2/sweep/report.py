"""CPU-only statistics for K02, computed from the individual worker records."""

import csv
import json
from collections import defaultdict
from itertools import product
from pathlib import Path

import numpy as np
from run import ARMS, FIXED, SCHEDULE, STEPS, STRIDE, V16, schedule

GATES = ("rel_F", "worst_F", "peak_df", "sd_dE", "max_dE")
COMPONENTS = ("setup_s", "prepare_s", "step_s", "sync_read_s", "check_s", "write_s")


def load(path):
    return json.loads(path.read_text())


def lines(path):
    return [json.loads(row) for row in path.read_text().splitlines()]


def records(path, phase):
    # The reduced archive keeps the source JSON of each worker in one file.
    reduced = path / (phase + ".jsonl")
    if reduced.exists():
        batch = lines(reduced)
    else:
        batch = []
        for row in lines(path / phase / "ledger.jsonl"):
            dest = path / phase / f"{row['index']:03d}"
            r = load(dest / "record.json")
            assert r["arm"] == row["arm"] and r["phase"] == row["phase"]
            if "seed" in r:
                assert r["seed"] == row["seed"]
            batch.append({**row, **r})
    winner = load(path / "selection.json")["winner"] if phase in ("confirm", "holdout") else None
    expected = schedule(phase, winner)
    assert len(batch) == len(expected)
    for i, row in enumerate(batch):
        assert row["index"] == i and row["rc"] == 0
        assert all(row[k] == v for k, v in expected[i].items())
        assert (
            row["props"]["DeviceName"] == "Apple M2 Pro" and row["props"]["Precision"] == "single"
        )
        assert row["props"]["UseCpuPme"] == "false" and 0 < row["setup_s"] < row["wall_s"]
    return batch


def screen(path, phase="accuracy"):
    rows = []
    for row in records(path, phase):
        frame = row["frames"]
        expected = 24 if phase == "accuracy" else 10
        assert len(frame) == expected
        x, y, c, u = [
            np.array([r[k] for r in frame]) for k in ("norm_df", "norm_ref", "peak_df", "dE")
        ]
        assert np.isfinite(x + y + c + u).all() and min(y) > 0
        assert len({(r["seed"], r["ps"]) for r in frame}) == expected
        rows.append(
            dict(
                phase=phase,
                arm=row["arm"],
                frames=expected,
                rel_F=np.linalg.norm(x) / np.linalg.norm(y),
                worst_F=max(x / y),
                peak_df=max(c),
                sd_dE=np.std(u),
                max_dE=max(abs(u)),
                wall_s=row["wall_s"],
            )
        )
    (base,) = [r for r in rows if r["arm"] == "v16"]
    for r in rows:
        r["worst_ratio"] = max(r[k] / base[k] for k in GATES)
        r["failed"] = "|".join(k for k in GATES if r[k] > base[k])
        r["pass_all"] = int(not r["failed"])
    return rows


def interval(d):
    # For a four-seed median the two-sided percentile bootstrap endpoints
    # equal its observed minimum and maximum (mass > 2.5% at either end).
    assert len(d) == 4
    return min(d), max(d)


def wall(path, phase):
    rows = records(path, phase)
    series = defaultdict(dict)
    for r in rows:
        assert [x["step"] for x in r["series"]] == list(range(0, STEPS + 1, STRIDE))
        assert all(
            np.isfinite(p["potential"] + p["kinetic"]) and 0 <= p["max_error_nm"] <= 1e-5
            for p in r["series"]
        )
        assert 0 < sum(r[k] for k in COMPONENTS) < r["wall_s"]
        series[r["arm"]][r["seed"]] = r
    seeds = SCHEDULE[phase]
    result = []
    for arm in ARMS:
        if arm not in series:
            continue
        a, b = series["v16"], series[arm]
        assert set(a) == set(b) == set(seeds)
        delta = [100 * (b[s]["wall_s"] / a[s]["wall_s"] - 1) for s in seeds]
        lo, hi = interval(delta)
        result.append(
            dict(
                phase=phase,
                arm=arm,
                n=len(seeds),
                base_s=np.median([a[s]["wall_s"] for s in seeds]),
                median_s=np.median([b[s]["wall_s"] for s in seeds]),
                paired_pct=np.median(delta),
                min_pct=lo,
                max_pct=hi,
                wins=sum(x < 0 for x in delta),
                first=sum(b[s]["slot"] < a[s]["slot"] for s in seeds),
            )
        )
    return result


def select(path):
    # Always retain a challenger, even when none beats the reference time.
    passed = {r["arm"] for r in screen(path) if r["pass_all"] and r["arm"] != "v16"}
    return min((r["paired_pct"], r["arm"]) for r in wall(path, "tune") if r["arm"] in passed)[1]


def effects(profile):
    # Within-seed matched edges of the 2**4 cube. Positive values cost time.
    names = ("z", "cutoff_pm", "bounds", "bits")
    levels = ((24, 26), (675, 700), ("normal", "mid"), (28, 32))
    arms = {v: f"z{v[0]}_r{v[1]}_{v[2]}_p{v[3]}" for v in product(*levels)}
    table = {(r["seed"], r["arm"]): r["wall_s"] for r in profile if r["phase"] == "tune"}
    out = []
    for j, field in enumerate(names):
        for seed in SCHEDULE["tune"]:
            delta = []
            for v, arm in arms.items():
                if v[j] == levels[j][0]:
                    alt = arms[v[:j] + (levels[j][1],) + v[j + 1 :]]
                    delta.append(100 * (table[seed, alt] / table[seed, arm] - 1))
            assert len(delta) == 8
            out.append(
                dict(
                    factor=field,
                    low=levels[j][0],
                    high=levels[j][1],
                    seed=seed,
                    n=8,
                    median_pct=np.median(delta),
                    min_pct=min(delta),
                    max_pct=max(delta),
                )
            )
    return out


def tables(path):
    meta = load(path / "setup.json")
    assert meta["arms"] == ARMS and meta["fixed"] == FIXED and meta["v16"] == V16
    winner = select(path)
    assert winner == load(path / "selection.json")["winner"]
    profile = []
    for phase in ("tune", "confirm"):
        for r in records(path, phase):
            fields = (
                "phase",
                "arm",
                "seed",
                "slot",
                "start",
                "end",
                "wall_s",
                *COMPONENTS,
                "xyz_sha",
            )
            profile.append(
                dict(
                    **{k: r[k] for k in fields},
                    residual_s=r["wall_s"] - sum(r[k] for k in COMPONENTS),
                    peak_error_nm=max(s["max_error_nm"] for s in r["series"]),
                )
            )
    return {
        "profile": profile,
        "accuracy": screen(path) + screen(path, "holdout"),
        "timing": wall(path, "tune") + wall(path, "confirm"),
        "effects": effects(profile),
    }


def summarize(path):
    out = path / "summary"
    out.mkdir()
    for name, rows in tables(path).items():
        with (out / (name + ".csv")).open("x", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
            w.writeheader()
            w.writerows(rows)
        print(name, len(rows), flush=True)


if __name__ == "__main__":
    import sys

    print(tables(Path(sys.argv[1]))["timing"][-1])
