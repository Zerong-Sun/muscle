"""Read both 5 ps replicas at the frozen V18 thresholds. No trajectory selection."""

import csv
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent / "v22"), str(HERE.parent / "v23"), str(HERE.parent / "v11")]
import audit23  # noqa: E402
import branched22 as b  # noqa: E402
import collective as model  # noqa: E402
import report as rep  # noqa: E402


def evaluate(out):
    meta = json.loads((out / "timing.json").read_text())
    shots = meta["shots"]
    with np.load(out / "shots.npz") as z:
        paths = z["paths"]
        ends = z["ends"]
    c = b.Joint()
    pairs, axis = audit23.axis()
    score = rep.score(paths, pairs, axis)
    states = model.states(paths)
    good = (states == 1) & (score >= 0.5)
    i, j = np.triu_indices(56, 3)
    ref = c.x[c.ca]
    orig = np.linalg.norm(ref[i] - ref[j], axis=1)
    native = (j - i >= 4) & (orig < 0.77)
    d = np.linalg.norm(paths[:, :, i] - paths[:, :, j], axis=-1)
    adj = np.linalg.norm(np.diff(paths, axis=2), axis=-1)
    retain = (d[:, :, native] <= 0.95).mean(axis=-1)
    summary = []
    times = []
    for t, job in enumerate(shots):
        y = ends[t]
        gate = c.check(y)
        geom = bool(gate["old_ok"] and gate["h_h"] == 0 and gate["h_heavy"] == 0)
        backbone = bool(
            0.28 <= adj[t].min()
            and adj[t].max() <= 0.44
            and d[t].min() >= 0.25
            and retain[t, -1] >= 0.70
        )
        opening = bool((states[t, -3:] == 1).all())
        exits = np.flatnonzero(good[t, :-1] & ~good[t, 1:]) + 1
        entries = np.flatnonzero(~good[t, :-1] & good[t, 1:]) + 1
        x = dict(id=job["id"], arm=job["arm"], rep=job["rep"])
        summary.append(
            dict(
                **x,
                geom=int(geom),
                backbone=int(backbone),
                native=float(retain[t, -1]),
                open_end=int(opening),
                start_ok=int(good[t, 0]),
                first_exit_ps=exits[0] / 10 if len(exits) else "",
                reentry=sum(bool((exits < e).any()) for e in entries),
                end_min=float(score[t, -3:].min()),
                end_1ps_min=float(score[t, -10:].min()),
                joint=int(geom and backbone and good[t, -3:].all()),
                last_1ps=int(geom and backbone and good[t, -10:].all()),
            )
        )
        for h in range(paths.shape[1]):
            times.append(
                dict(
                    **x,
                    time_ps=h / 10,
                    state=states[t, h],
                    projection=score[t, h],
                    native=retain[t, h],
                    joint_frame=int(good[t, h]),
                )
            )
    return summary, times


def save(out):
    for rows, name in zip(evaluate(out), ["summary.csv", "frames.csv"], strict=True):
        with (out / name).open("x") as f:
            w = csv.DictWriter(f, rows[0], lineterminator="\n")
            w.writeheader()
            w.writerows(rows)


if __name__ == "__main__":
    save(Path(sys.argv[1]))
