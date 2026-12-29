"""Reduce a completed V17 timing/probe snapshot without opening an OpenMM Context.

This optional ingestion step needs the original scratch files. The CPU audit
uses only the resulting immutable tables and the tracked V13 and V16 records.
"""

import argparse
import csv
import json
import shutil
from collections import Counter
from datetime import datetime, timedelta, timezone
from hashlib import sha256
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
FRONT = HERE.parents[2]
MD = FRONT.parents[1]
SYSTEMS = {
    "w": (2685, 895, "28x32x27"),
    "v": (8867, 2761, "42x40x36"),
    "q": (10740, 3580, "28x64x54"),
    "d": (17734, 5522, "42x40x72"),
}
PLAN = {
    "probe": (17501, 4, 2000),
    "confirm": (17201, 12, 5000),
    "sustained": (17401, 12, 25000),
    "recheck": (17601, 6, 25000),
}


def write(path, rows):
    with path.open("x", newline="") as f:
        out = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        out.writeheader()
        out.writerows(rows)


def events(lines):
    """Skip setup. Keep cumulative kernel ticks, calls and inter-event gaps."""
    ticks, calls = Counter(), Counter()
    queue, spans = None, []
    for line in lines:
        if not line.startswith("E,"):
            continue
        _, name, start, end, _, _, status, q = line.strip().split(",")
        if queue is None:
            if name != "calcCenterOfMassMomentum":
                continue
            queue = q
        a, b = int(start), int(end)
        assert queue == q and status == "0" and b >= a
        spans.append((a, b))
        ticks[name] += b - a
        calls[name] += 1
    assert calls["computeKineticEnergy"]
    # A few OpenCL timestamp intervals overlap even for a single queue.
    # Use the complement of the union, never the sum of signed gaps.
    last, gap = min(spans)[0], 0
    for start, end in sorted(spans):
        gap += max(0, start - last)
        last = max(end, last)
    return ticks, calls, gap


def capture(src, dest):
    dest.mkdir(parents=True, exist_ok=False)
    bcc = FRONT / "gpu"
    hashes = []
    for rel, name in (
        ("results/device.json", "bcc_device.json"),
        ("results/runs.csv", "bcc_runs.csv"),
        ("results/events.csv.gz", "bcc_events.csv.gz"),
        ("results/frames.csv", "bcc_frames.csv"),
        ("gather2/results/rerun_g.csv", "loop_segments.csv"),
        ("gather2/results/frames.csv", "loop_frames.csv"),
        ("gather2/results/raw.sha256", "loop_raw.sha256"),
    ):
        shutil.copyfile(bcc / rel, dest / name)
        hashes.append((f"frontier/gpu/{rel}", sha256((bcc / rel).read_bytes()).hexdigest()))
    for rel in (
        "campaign.py",
        "collect.py",
        "device.py",
        "run.py",
        "generate.py",
        "gather2/bench.py",
        "gather2/generate.py",
        "gather2/summary.py",
    ):
        hashes.append((f"frontier/gpu/{rel}", sha256((bcc / rel).read_bytes()).hexdigest()))
    for rel in (
        "systems17.py",
        "run17.py",
        "device17.py",
        "campaign17.py",
        "generate17.py",
        "timing17.py",
        "physics17.py",
    ):
        hashes.append(
            (
                f"gpu/diagnosis/v17/{rel}",
                sha256((MD / "gpu/diagnosis/v17" / rel).read_bytes()).hexdigest(),
            )
        )

    def record(name):
        path = src / name
        hashes.append(("scratch/" + name, sha256(path.read_bytes()).hexdigest()))
        return path

    for name in ("manage.log", "gpu_util.csv", "load.csv", "systems17.log"):
        shutil.copyfile(record(name), dest / name)
    for prefix in ("", "probe/"):
        for plugin in ("tileplugin", "gatherplugin"):
            record(f"{prefix}{plugin}/libOpenMMOpenCL.dylib")
    for name in (
        "gen/Gather.cpp",
        "gen/Deposit.cpp",
        "warm.gro",
        "topol.top",
        "topol_Protein.itp",
        "topol_Other2.itp",
    ):
        record(name)
    assert json.loads(record("system.json").read_text())["timebase"] == [125, 3]
    plan = (src / "campaign.log").read_text().splitlines() + (
        src / "recheck.log"
    ).read_text().splitlines()
    runs, kernels = [], []
    for phase, (seed0, n, steps) in PLAN.items():
        for case, (atoms, _, grid) in SYSTEMS.items():
            for seed in range(seed0, seed0 + n):
                prefix = f"{phase}_{case}_"
                order = [tag for tag in plan if tag.startswith(prefix) and tag.endswith(f"_{seed}")]
                assert sorted(order) == [f"{prefix}{a}_{seed}" for a in ("ctrl", "linear")]
                for rank, tag in enumerate(order):
                    arm = tag.split("_")[2]
                    meta = json.loads(record(tag + ".json").read_text())
                    view = (
                        None
                        if (case, arm) == ("v", "ctrl")
                        else ("0,64" if arm == "ctrl" else "1,64")
                    )
                    assert (
                        meta["steps"],
                        meta["case"],
                        meta["variant"],
                        meta["seed"],
                        meta["interval"],
                        meta["layout"],
                        meta["view"],
                    ) == (steps, case, arm, seed, 250, "2,7,8,9,0,256", view)
                    assert "x".join(map(str, meta["grid"])) == grid
                    assert meta["openmm"] == "b399af4725573963b46d6c1083fdcf7a37615857"
                    assert (
                        meta["props"] == json.loads((dest / "bcc_device.json").read_text())["props"]
                    )
                    assert meta["mode"] == ("events" if phase == "probe" else "timed")
                    timer = record(tag + ".time")
                    wall = float(timer.read_text())
                    end = datetime.fromtimestamp(
                        timer.stat().st_mtime, timezone(timedelta(hours=8))
                    )

                    init, loop = meta["init_s"], meta["loop_s"]
                    assert min(init, loop) > 0 and init + loop < wall
                    energy = np.loadtxt(record(tag + ".csv"), delimiter=",", skiprows=1)
                    assert np.isfinite(energy).all() and np.array_equal(
                        energy[:, 0], np.arange(steps // 250 + 1) * 0.5
                    )
                    log = record(tag + ".log").read_text().splitlines()
                    assert [r for r in log if r.startswith("V16 ")] == ["V16 2,7,8,9,0,256 0"]
                    assert [r for r in log if r.startswith("V17 ")] == (
                        [] if view is None else [f"V17 {atoms} {view.replace(',', ' ')}"]
                    )
                    gap = ""
                    if phase == "probe":
                        ticks, calls, gap = events(log)
                        for name in sorted(calls):
                            kernels.append(
                                dict(tag=tag, kernel=name, calls=calls[name], ticks=ticks[name])
                            )
                    else:
                        assert not any(r.startswith("E,") for r in log)
                    runs.append(
                        dict(
                            tag=tag,
                            phase=phase,
                            case=case,
                            arm=arm,
                            seed=seed,
                            steps=steps,
                            order=rank,
                            init_s=init,
                            loop_s=loop,
                            wall_s=wall,
                            gap_ticks=gap,
                            timer_mtime=end.isoformat(),
                        )
                    )
    write(dest / "v17_runs.csv", runs)
    write(dest / "v17_kernels.csv", kernels)
    frames = []
    for case, (atoms, _, _) in SYSTEMS.items():
        with np.load(record(f"held_{case}.npz")) as x:
            positions, seeds, ps = x["x"], x["seed"], x["ps"]
        assert positions.shape == (len(seeds), atoms, 3)
        digest = sha256(positions.tobytes()).hexdigest()
        if case == "v":
            with np.load(MD / "gpu/diagnosis/results/v16/held.npz") as h:
                assert np.array_equal(positions[:24], h["x"])
        data = {}
        for arm in ("ref", "ctrl", "linear"):
            with np.load(record(f"eval_{case}_{arm}.npz")) as z:
                assert z["x_sha256"].item() == digest
                assert np.array_equal(z["seed"], seeds) and np.array_equal(z["ps"], ps)
                data[arm] = {k: z[k] for k in ("F", "E", "R", "U")}
        for k in ("F", "R", "U"):
            assert data["ctrl"][k].tobytes() == data["linear"][k].tobytes()
        for i, s in enumerate(seeds):
            ref, ctrl, alt = (data[a] for a in ("ref", "ctrl", "linear"))
            delta = ctrl["F"][i] - ref["F"][i]
            frames.append(
                dict(
                    case=case,
                    seed=s,
                    ps=ps[i],
                    norm_df=np.linalg.norm(delta),
                    norm_ref=np.linalg.norm(ref["F"][i]),
                    max_component=np.abs(delta).max(),
                    dE=ctrl["E"][i] - ref["E"][i],
                    linear_dE=alt["E"][i] - ref["E"][i],
                    ctrl_F=sha256(ctrl["F"][i].tobytes()).hexdigest(),
                    linear_F=sha256(alt["F"][i].tobytes()).hexdigest(),
                )
            )
    write(dest / "v17_frames.csv", frames)
    # Only a single complete 1 ns water pair was available at the cutoff.
    for arm in ("ctrl", "linear"):
        path = record(f"ns_w_{arm}_101.csv")
        assert len(path.read_text().splitlines()) == 2002
        (dest / path.name).write_text(path.read_text())
    (dest / "sources.sha256").write_text("".join(f"{h}  {p}\n" for p, h in sorted(hashes)))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without Python optimization")
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("scratch", type=Path)
    ap.add_argument("new_destination", type=Path)
    args = ap.parse_args()
    capture(args.scratch, args.new_destination)
