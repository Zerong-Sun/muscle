"""Package completed K02 runs or verify the reduced K02 archive using only NumPy."""

import argparse
import csv
import json
import os
import shutil
from datetime import datetime
from pathlib import Path

import numpy as np
import report
from bounds import KERNEL, SITE, static_bounds
from metrics import PRIMARY, evaluate
from run import ARMS, BASE, HERE, MD, SCHEDULE, STEPS, STRIDE, V1, digest, dump, schedule, stamp

ARCHIVE = HERE / "results/2026-12-29/E1/K02"
REFERENCE = V1 / "results/2026-12-29/E1/reference.npz"
PHASES = ("accuracy", "tune", "confirm", "holdout")


def write_csv(path, rows):
    with path.open("x", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def check_rows(path, rows):
    with path.open() as f:
        expected = list(csv.DictReader(f))
    assert len(rows) == len(expected), path
    for i, row in enumerate(rows):
        other = expected[i]
        assert row.keys() == other.keys()
        for k, v in row.items():
            if isinstance(v, (float, np.floating)):
                assert np.isclose(v, float(other[k]), rtol=1e-10, atol=1e-12), (path, i, k)
            else:
                assert str(v) == other[k], (path, i, k)


def monitor_rows(guard):
    monitor = report.lines(guard)
    assert monitor[0]["phase"] == "before" and monitor[-1]["phase"] == "end"
    assert monitor[-1]["rc"] == 0 and not monitor[-1]["overlap"]
    assert all(row["foreign"] == 0 for row in monitor[:-1])
    assert any(row["own"] > 0 for row in monitor[:-1])
    t = [datetime.fromisoformat(r["time"]) for r in monitor]
    assert t == sorted(t)
    return monitor


def frame_reference(phase):
    if phase == "accuracy":
        with np.load(BASE / "v16/held.npz") as h, np.load(BASE / "v16/truth.npz") as truth:
            labels = [(int(s), t * 0.002) for s in h["seeds"] for t in h["steps"]]
            ref = truth["F"]
    else:
        assert phase == "holdout"
        with np.load(BASE / "v13/reference.npz") as truth:
            labels = [(202, t) for t in range(50, 1000, 100)]
            ref = truth["tight_F"][9:]
    return labels, np.linalg.norm(ref.reshape(len(labels), -1), axis=1)


def collect(src, dest, guard):
    monitor = monitor_rows(guard)
    files = (HERE / "archive.py", HERE / "bounds.py", V1 / "metrics.py", REFERENCE, KERNEL, SITE)
    ff = Path(os.environ.get("GMX_INC", "/opt/homebrew/share/gromacs/top")) / "amber99sb.ff"
    includes = ["forcefield.itp", "ffnonbonded.itp", "ffbonded.itp", "ions.itp", "tip3p.itp"]
    dest.mkdir(parents=True)
    for name in ("setup.json", "selection.json", "accuracy_load.jsonl", "timed_load.jsonl"):
        shutil.copyfile(src / name, dest / name)
    extra = dict(
        captured=stamp(),
        monitor_sha256=digest(guard),
        monitor_n=len(monitor) - 1,
        amber99sb_at_pack={f: digest(ff / f) for f in includes},
        sources={str(p.relative_to(MD)): digest(p) for p in files},
    )
    dump(dest / "audit.json", extra)
    with np.load(REFERENCE) as z:
        ca = z["villin_ca"]
    xyz = {}
    winner = report.select(src)
    for phase in PHASES:
        assert report.load(src / phase / "jobs.json") == schedule(phase, winner)
        with (dest / (phase + ".jsonl")).open("x") as out:
            for row in report.records(src, phase):
                child = src / phase / f"{row['index']:03d}"
                if phase in ("tune", "confirm"):
                    path = child / "xyz.npy"
                    assert digest(path) == row["xyz_sha"]
                    a = np.load(path, allow_pickle=False)
                    assert a.shape == (3, 8867, 3) and np.isfinite(a).all()
                    xyz[f"{phase}_{row['index']}"] = a[:, ca, :]
                log = (child / "log.txt").read_text()
                assert "/Users/" not in log and "/private/" not in log, child
                print(
                    json.dumps(dict(**row, log=log), separators=(",", ":"), allow_nan=False),
                    file=out,
                )
    with (dest / "ca.npz").open("xb") as f:
        np.savez_compressed(f, **xyz)
    for name, rows in report.tables(dest).items():
        check_rows(src / "summary" / (name + ".csv"), rows)
        shutil.copyfile(src / "summary" / (name + ".csv"), dest / (name + ".csv"))
    write_csv(dest / "quality.csv", quality(dest))
    write_csv(dest / "sensors.csv", sensors(dest))
    write_csv(dest / "bounds.csv", static_bounds())
    with (dest / "SHA256SUMS").open("x") as f:
        for p in sorted(dest.iterdir()):
            if p.name != "SHA256SUMS":
                print(digest(p), p.name, sep="  ", file=f)


def quality(dest):
    rows = []
    with np.load(REFERENCE) as ref, np.load(dest / "ca.npz") as ca:
        assert len(ca.files) == 84
        for phase in ("tune", "confirm"):
            records = report.records(dest, phase)
            for arm in dict.fromkeys(r["arm"] for r in records):
                jobs = [r for r in records if r["arm"] == arm]
                assert [r["seed"] for r in jobs] == SCHEDULE[phase]
                frames = np.concatenate([ca[f"{phase}_{r['index']}"][1:] for r in jobs])
                assert frames.shape == (8, 35, 3)
                stats = evaluate(ref["villin_initial"], frames, np.ones(8), ref["villin_refs"])[0]
                measures = {
                    prefix + k: stats[prefix + k] for prefix in ("", "ref_") for k in PRIMARY
                }
                rows.append(
                    dict(
                        phase=phase,
                        arm=arm,
                        n=4,
                        frames=len(frames),
                        **measures,
                        pass_all=stats["pass_all"],
                    )
                )
    return rows


def sensors(dest):
    result = []
    for phase in ("accuracy", "timed"):
        rows = report.lines(dest / (phase + "_load.jsonl"))
        assert rows and all("unavailable" not in r for r in rows)
        result.append(
            dict(
                phase=phase,
                n=len(rows),
                min_C=min(r["die_max_C"] for r in rows),
                max_C=max(r["die_max_C"] for r in rows),
                min_load1=min(r["load1"] for r in rows),
                max_load1=max(r["load1"] for r in rows),
                median_gpu_pct=np.median([r["gpu_pct"] for r in rows]),
                max_thermal_state=max(r["thermal_state"] for r in rows),
                other_v17=max(r["other_v17"] for r in rows),
            )
        )
    return result


def verify(dest, guard=None):
    for line in (dest / "SHA256SUMS").read_text().splitlines():
        h, name = line.split("  ")
        assert digest(dest / name) == h, name
    for file in ("setup.json", "audit.json"):
        for name, h in report.load(dest / file)["sources"].items():
            assert digest(MD / name) == h, name
    setup = report.load(dest / "setup.json")
    assert setup["seeds"] == SCHEDULE and setup["steps"] == STEPS and setup["stride"] == STRIDE
    if guard:
        audit = report.load(dest / "audit.json")
        assert audit["monitor_sha256"] == digest(guard)
        monitor = monitor_rows(guard)
        assert audit["monitor_n"] == len(monitor) - 1
        t0, t1 = [datetime.fromisoformat(monitor[i]["time"]) for i in (0, -1)]
    selected = datetime.fromisoformat(report.load(dest / "selection.json")["selected_at"])
    previous = None
    for phase in PHASES:
        jobs = report.records(dest, phase)
        if phase in ("accuracy", "holdout"):
            labels, norms = frame_reference(phase)
        print(phase, len(jobs), "processes")
        for r in jobs:
            start, end = (datetime.fromisoformat(r[k]) for k in ("start", "end"))
            assert abs((end - start).total_seconds() - r["wall_s"]) < 0.1
            assert previous is None or previous <= start
            previous = end
            if guard and phase != "accuracy":
                assert t0 <= start <= end <= t1
            if phase in ("accuracy", "holdout"):
                frames = r["frames"]
                assert [(f["seed"], f["ps"]) for f in frames] == labels
                np.testing.assert_allclose([f["norm_ref"] for f in frames], norms, rtol=1e-12)
                assert all(len(bytes.fromhex(f["F_sha"])) == 32 for f in frames)
            if phase in ("accuracy", "tune"):
                assert end <= selected
            else:
                assert start >= selected
            if r["arm"] == "v16":
                assert "V16 2,7,8,9,0,256 0" in r["log"]
            if r["arm"].startswith("z"):
                arm = ARMS[r["arm"]]
                prefix = "BCC rect 32 30 " + str(arm["grid"][2]) + " " + str(arm["cutoff_nm"]) + " "
                assert prefix in r["log"]
    for name, rows in report.tables(dest).items():
        check_rows(dest / (name + ".csv"), rows)
    check_rows(dest / "quality.csv", quality(dest))
    check_rows(dest / "sensors.csv", sensors(dest))
    check_rows(dest / "bounds.csv", static_bounds())
    print("K02 verified")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without Python optimization")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pack", type=Path, help="completed device output")
    parser.add_argument("--guard", type=Path, help="v2/exclusive.py monitor for the timed stage")
    parser.add_argument("--dest", type=Path, default=ARCHIVE)
    args = parser.parse_args()
    if args.pack:
        if not args.guard:
            parser.error("--pack needs --guard")
        collect(args.pack, args.dest, args.guard)
    verify(args.dest, args.guard)
