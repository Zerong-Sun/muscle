"""30 ps A-only replay. Freeze before any comparison with longer references."""

import itertools
import json
import sys
import time
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from explore import (
    ATOMIC,
    BASE,
    CA,
    START,
    changes,
    digest,
    group_key,
    read,
    require,
    save,
    validate,
)
from holdout import window_sets

RET = BASE / "returns"
OUT = HERE / "results/2026-12-29/r01"
CUTS = (1, 5, 10, 20, 30)


def inputs():
    validate(HERE / "plan.sha256")
    source = json.loads((RET / "freeze.json").read_text())
    for k, p in dict(
        start=START,
        model=ATOMIC / "search_atomic.py",
        code=ATOMIC / "return_runs.py",
        plan=ATOMIC / "RETURN.md",
        costs=RET / "costs.csv",
    ).items():
        require(source[k] == digest(p), k)
    rows = read(RET / "costs.csv")
    require([int(r["replica"]) for r in rows] == list(range(1, 7)), "replicas")
    for r in rows:
        require(digest(RET / r["filename"]) == r["sha256"] and int(r["steps"]) == 15000, "costs")
    return rows


def freeze(out):
    rows = inputs()
    out.mkdir(parents=True)
    counts = []
    buckets = {(ps, k): defaultdict(dict) for ps in CUTS for k in ("tail", "sliding")}
    for r in rows:
        rep = int(r["replica"])
        with np.load(RET / r["filename"]) as z:
            f = z["frames"]
        require(f.shape == (300, 582, 3) and np.isfinite(f).all(), "frames")
        windows = window_sets(changes(f[:, CA]))
        for t, w in enumerate(windows, 4):
            for tri in itertools.combinations(np.flatnonzero(w), 3):
                g = group_key(tri)
                for ps in CUTS:
                    if t == 10 * ps:
                        buckets[ps, "tail"][g][rep] = t
                    if t <= 10 * ps:
                        buckets[ps, "sliding"][g].setdefault(rep, t)
        for ps in CUTS:
            c = windows[: 10 * ps - 3].sum(1)
            counts.append(
                dict(
                    replica=rep,
                    ps=ps,
                    tail_pairs=c[-1],
                    slide_max=c.max(),
                    windows=len(c),
                    windows_ge3=int((c >= 3).sum()),
                )
            )
    save(out / "windows.csv", counts)
    overview = []
    rows = []
    for (ps, mode), b in buckets.items():
        overview.append(
            dict(
                ps=ps,
                mode=mode,
                replicas=len({i for g in b.values() for i in g}),
                groups=len(b),
                repeated=sum(len(s) >= 2 for s in b.values()),
            )
        )
        for g in sorted(b):
            rows.append(
                dict(
                    ps=ps,
                    mode=mode,
                    group=g,
                    support=len(b[g]),
                    replica_first_frame=" ".join(f"{r}={t}" for r, t in b[g].items()),
                )
            )
    save(out / "prefix.csv", overview)
    save(out / "groups.csv", rows, "ps mode group support replica_first_frame".split())
    b = buckets[30, "sliding"]
    selected = sorted((g for g in b if len(b[g]) >= 2), key=lambda g: (-len(b[g]), g))[:4]
    centers = []
    for rank, g in enumerate(selected, 1):
        t, r = min((t, r) for r, t in b[g].items())
        centers.append(dict(rank=rank, group=g, support=len(b[g]), replica=r, frame=t, ps=t / 10))
    save(out / "centers.csv", centers, "rank group support replica frame ps".split())
    lock = dict(
        source=digest(RET / "freeze.json"),
        plan=digest(HERE / "plan.sha256"),
        code=digest(Path(__file__)),
        helpers=[digest(HERE.parent / n) for n in ("explore.py", "holdout.py")],
        files={p.name: digest(p) for p in sorted(out.glob("*.csv"))},
    )
    (out / "freeze.json").write_text(json.dumps(lock, indent=2) + "\n")
    print("Frozen", digest(out / "freeze.json"), flush=True)


def run(args):
    r, j, out = args
    sys.path.insert(0, str(ATOMIC))
    from search_atomic import Model

    t = time.monotonic()
    c = time.process_time()
    i = 2 * (int(r["rank"]) - 1) + j
    stream = 9564000 + i
    velocity = 9564100 + i
    with np.load(RET / f"return_{r['replica']}.npz") as z:
        x = z["frames"][int(r["frame"]) - 1].astype(float)
    m = Model(START, stream)
    f, v, e = m.run(x, None, velocity, n=50)
    valid = m.describe(f)[0]
    path = out / f"shot_{r['rank']}_{j}.npz"
    np.savez_compressed(path, initial=x, frames=f, energy=e, final_v=v)
    return dict(
        rank=r["rank"],
        shot=j,
        stream=stream,
        velocity=velocity,
        steps=2500,
        ps=5,
        valid=valid,
        cpu_s=time.process_time() - c,
        wall_s=time.monotonic() - t,
        filename=path.name,
        sha256=digest(path),
    )


def simulate(out):
    sel = out / "selection"
    freeze(sel)
    centers = read(sel / "centers.csv")
    print(centers, flush=True)
    if not centers:
        return
    shots = out / "shots"
    shots.mkdir()
    t = time.monotonic()
    with ProcessPoolExecutor(3) as pool:
        rows = list(pool.map(run, [(r, j, shots) for r in centers for j in (1, 2)]))
    save(shots / "costs.csv", rows)
    lock = dict(
        selection=digest(sel / "freeze.json"),
        elapsed=time.monotonic() - t,
        costs=digest(shots / "costs.csv"),
    )
    (shots / "freeze.json").write_text(json.dumps(lock, indent=2) + "\n")


if __name__ == "__main__":
    simulate(Path(sys.argv[1]) if len(sys.argv) > 1 else OUT)
