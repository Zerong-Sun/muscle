"""Run in a separate staging directory containing only A and these sources."""

import csv
import hashlib
import json
import platform
import subprocess
import sys
import tempfile
import time
from pathlib import Path

import numpy as np
from model import STEPS, Geometry, load_kernel, propagate
from policy import ARMS, ROUNDS, SEEDS, frontier, proposals, reap_like, select

HERE = Path(__file__).resolve().parent
FILES = ["search.py", "model.py", "policy.py", "propagate.cpp", "PROTOCOL.md"]
CXX = ["c++", "-std=c++17", "-O3", "-ffp-contract=off", "-shared", "-fPIC"]
clock = time.process_time


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def table(path, rows):
    with path.open("x", newline="") as fp:
        writer = csv.DictWriter(fp, list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def launches(arm, nodes, r, selected, weights):
    """Return (parent, source, proposal_id). No path child resamples velocity."""
    ok = [n for n in nodes if n["ok"]]
    jobs = []
    if arm == "direct":
        if r % 2:
            return [(p, "continue", -1) for p in nodes[-4:]]
        return [(None, "proposal", p) for p in selected[2 * r : 2 * r + 4]]
    if arm == "hybrid":
        jobs.extend((None, "proposal", p) for p in selected[2 * r : 2 * r + 2])
    if arm in ("frontier", "hybrid"):
        choices = frontier(ok, 4)
        if arm == "hybrid" and len(choices) == 4:
            choices = [choices[(r - 1) % 3], choices[-1]]
        jobs.extend((n, why, -1) for n, why in choices[: 4 - len(jobs)])
    if arm == "reap_like":
        jobs.extend((n, why, -1) for n, why in reap_like(ok, weights))
    return jobs + [(None, "A", -1)] * (4 - len(jobs))


def trial(lib, path, arm, seed, folder):
    start = clock()
    begin = time.perf_counter()
    a = np.ascontiguousarray(np.load(path), dtype=float)
    g = Geometry(a)
    run = f"{path.stem}_{seed}_{arm}"
    info = dict(run=run, case=path.stem, arm=arm, seed=seed)
    init = clock()
    pool, selected, feats = np.empty((0, *a.shape)), [], np.empty((0, 4))
    if arm in ("direct", "hybrid"):
        pool = proposals(g, np.random.default_rng([seed, 0]))
        selected, feats = select(g, pool)
    built = clock()
    nodes, ledger, history = [], [], []
    weights = np.ones(3) / 3
    for r in range(ROUNDS):
        jobs = launches(arm, nodes, r, selected, weights)
        traces, rows, nominees = [], [], []
        md_cpu = check_cpu = 0.0
        for slot in range(8):
            t = clock()
            rng = np.random.default_rng([seed, 1 + r, slot])
            idx = 8 * r + slot
            parent = None
            x, root, proposal = a, idx, -1
            v = rng.normal(size=a.shape)
            if slot < 4:
                parent, source, proposal = jobs[slot]
                if parent is not None:
                    x, v, root = parent["x"], parent["v"], parent["root"]
                elif proposal >= 0:
                    x = pool[proposal]
                elif source == "proposal":
                    source = "fallback_A"
            else:
                target = (slot - 4) // 2
                if target < len(nominees):
                    parent = nominees[target]
                    x, root, source = parent["x"], parent["root"], "challenge"
                else:
                    source = "calibration_A"
            frames, end_v = propagate(lib, a, x, v, rng.normal(size=(STEPS, *a.shape)))
            elapsed = clock() - t
            if slot < 4:
                md_cpu += elapsed
            else:
                check_cpu += elapsed
            # Screen exactly the stored coordinates. Full precision for continuation.
            trace = np.rint((frames - a) * 10000)
            if abs(trace).max() > 32767:
                raise ValueError("trace outside integer range")
            traces.append(trace.astype(np.int16))
            stored = a + trace / 10000
            ok, radius, contacts, pose, slow, vector = g.progress(stored[-1])
            center = (
                a + traces[parent["id"] % 8][-1] / 10000 if source == "challenge" else stored[-1]
            )
            gate = g.gate(stored[-3:], center)
            rows.append(
                dict(
                    id=idx,
                    source=source,
                    parent=-1 if parent is None else parent["id"],
                    root=root,
                    proposal=proposal,
                    gate=gate,
                    radius=radius,
                    contacts=contacts,
                    pose=pose,
                    slow=slow,
                    ok=ok,
                    delta_A=radius - (parent["radius"] if parent else 0.0),
                )
            )
            if slot < 4:
                nodes.append(dict(**rows[-1], x=frames[-1], v=end_v, vector=vector))
            if slot == 3:
                eligible = [n for n in nodes[-4:] if n["gate"] == "pass"]
                nominees = sorted(eligible, key=lambda n: (-n["contacts"], -n["pose"]))[:2]
        dest = folder / f"{run}_{r + 1}.npz"
        extra = (
            dict(pool=pool.astype("f4"), selected=np.array(selected, int), feats=feats)
            if r == 0
            else {}
        )
        np.savez_compressed(dest, traces=traces, nodes=json.dumps(rows), weights=weights, **extra)
        checksum = digest(dest)
        history.append(
            dict(
                **info,
                round=r + 1,
                steps=(r + 1) * 8 * STEPS,
                path=dest.name,
                sha256=checksum,
                cpu_s=clock() - start,
                wall_s=time.perf_counter() - begin,
                explore_s=md_cpu,
                verify_s=check_cpu,
                bytes=dest.stat().st_size,
            )
        )
        ledger.extend(dict(run=run, **row) for row in rows)
    last = history[-1]
    cost = dict(
        **info,
        n=len(a),
        steps=last["steps"],
        load_model_s=init - start,
        proposals_s=built - init,
        explore_s=sum(h["explore_s"] for h in history),
        verify_s=sum(h["verify_s"] for h in history),
        cpu_s=last["cpu_s"],
        wall_s=last["wall_s"],
        bytes=sum(h["bytes"] for h in history),
    )
    return cost, history, ledger


def main(inputs, out):
    tick = time.perf_counter()
    paths = sorted(inputs.glob("*.npy"))
    if not paths:
        raise ValueError("no tasks")
    folder = out / "predictions"
    folder.mkdir(exist_ok=False, parents=True)
    meta = dict(
        inputs={p.name: digest(p) for p in paths},
        code={p: digest(HERE / p) for p in FILES},
        python=sys.version,
        numpy=np.__version__,
        platform=platform.platform(),
        compiler=subprocess.check_output(["c++", "--version"], text=True).splitlines()[0],
        flags=CXX,
        started=time.strftime("%Y-%m-%dT%H:%M:%S%z"),
    )
    costs, stages, ledger = [], [], []
    with tempfile.TemporaryDirectory() as tmp:
        libpath = Path(tmp) / "kernel.so"
        subprocess.run([*CXX, str(HERE / "propagate.cpp"), "-o", str(libpath)], check=True)
        lib = load_kernel(libpath)
        meta["compile_setup_wall_s"] = time.perf_counter() - tick
        for path in paths:
            for i, seed in enumerate(SEEDS):
                for arm in ARMS[i % 5 :] + ARMS[: i % 5]:
                    cost, history, rows = trial(lib, path, arm, seed, folder)
                    costs.append(cost)
                    stages.extend(history)
                    ledger.extend(rows)
                print(path.stem, seed, "elapsed", round(time.perf_counter() - tick, 2), flush=True)
    table(out / "costs.csv", costs)
    table(out / "rounds.csv", stages)
    table(out / "segments.csv", ledger)
    meta["wall_s"] = time.perf_counter() - tick
    meta["ended"] = time.strftime("%Y-%m-%dT%H:%M:%S%z")
    meta["tables"] = {p: digest(out / p) for p in ("costs.csv", "rounds.csv", "segments.csv")}
    (out / "freeze.json").write_text(json.dumps(meta, indent=2) + "\n")


if __name__ == "__main__":
    main(*map(Path, sys.argv[1:]))
