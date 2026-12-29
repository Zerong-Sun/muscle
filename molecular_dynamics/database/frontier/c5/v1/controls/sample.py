"""Independent launches of a two-hidden-state toy chain. No reference answers here."""

import csv
import hashlib
import json
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
CONFIG = json.loads((HERE / "protocol.json").read_text())
ARCHIVE = HERE / "results" / "2026-12-29" / CONFIG["name"]


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def write_rows(path, records):
    with path.open("x", newline="") as f:
        w = csv.DictWriter(f, fieldnames=records[0], lineterminator="\n")
        w.writeheader()
        w.writerows(records)


def write_json(path, data):
    with path.open("x") as f:
        json.dump(data, f, ensure_ascii=False, indent=2, allow_nan=False)
        f.write("\n")


def launch(spec, initial, seed, n):
    """First absorption indicator in B and number of discrete steps to either end."""
    p = np.asarray(spec["exit"])
    b = np.asarray(spec["b"])
    switch = spec["switch"]
    if (p <= 0).any() or switch < 0 or (p + switch > 1).any() or ((b < 0) | (b > 1)).any():
        raise ValueError("invalid transition law")
    rng = np.random.default_rng(seed)
    state = np.full(n, initial, dtype=np.int8)
    active = np.arange(n)
    hit = np.empty(n, dtype=np.int8)
    time_to_exit = np.zeros(n, dtype=np.int32)
    while active.size:
        time_to_exit[active] += 1
        s = state[active]
        u = rng.random(active.size)
        done = u < p[s]
        hit[active[done]] = u[done] < p[s[done]] * b[s[done]]
        state[active[~done & (u < p[s] + switch)]] ^= 1
        active = active[~done]
    return hit, time_to_exit


def deadline(hits, steps, cap):
    """A hit exactly on the last observed step is known."""
    return np.where(steps > cap, -1, hits), np.minimum(steps, cap)


def u_stat(d):
    d = np.asarray(d, dtype=np.float64)
    if d.ndim != 1 or len(d) < 2 or not np.isin(d, [-1, 0, 1]).all():
        raise ValueError("need at least two complete pairs of binary observations")
    return (d.sum() ** 2 - d @ d) / (len(d) * (len(d) - 1))


def summarize(hits, steps):
    if (
        hits.shape != steps.shape
        or hits.ndim != 2
        or hits.shape[0] != 2
        or not np.isin(hits, [-1, 0, 1]).all()
        or (steps <= 0).any()
    ):
        raise ValueError("invalid paired launches")
    unresolved = (hits == -1).sum(axis=1)
    p = (hits == 1).mean(axis=1)
    incomplete = bool(unresolved.sum())
    return dict(
        unknown0=unresolved[0],
        unknown1=unresolved[1],
        observed_B0=p[0],
        observed_B1=p[1],
        q0=None if incomplete else p[0],
        q1=None if incomplete else p[1],
        t0=None if incomplete else steps[0].mean(),
        t1=None if incomplete else steps[1].mean(),
        U=None if incomplete else u_stat(hits[1].astype(float) - hits[0]),
        naive_squared=None if incomplete else (p[1] - p[0]) ** 2,
    )


def sample(out):
    n, blocks = CONFIG["launch_pairs_per_block"], CONFIG["blocks"]
    seed = CONFIG["seed"]
    raw, costs, pairs = {}, [], []
    for case_id, spec in enumerate(CONFIG["cases"]):
        name = spec["case"]
        reuse = spec.get("reuse")
        if reuse:
            parent = next(x for x in CONFIG["cases"] if x["case"] == reuse)
            if any(spec[k] != parent[k] for k in ("exit", "b", "switch")):
                raise ValueError("cannot change the process in a window contrast")
        all_hits, all_steps = [], []
        for block in range(blocks):
            wall, cpu = time.perf_counter(), time.process_time()
            if reuse:
                hit, steps = deadline(
                    raw[reuse + "_hit"][block], raw[reuse + "_steps"][block], spec["cap"]
                )
            else:
                runs = [launch(spec, side, [seed, case_id, block, side], n) for side in (0, 1)]
                hit, steps = (np.stack(v) for v in zip(*runs, strict=True))
            all_hits.append(hit)
            all_steps.append(steps)
            pairs.append(dict(case=name, block=block, n=n, **summarize(hit, steps)))
            costs.append(
                dict(
                    case=name,
                    block=block,
                    seed_root=seed,
                    stream_case=reuse or name,
                    new_launches=0 if reuse else 2 * n,
                    new_ticks=0 if reuse else steps.sum(),
                    wall_s=time.perf_counter() - wall,
                    cpu_s=time.process_time() - cpu,
                    gpu_s=0,
                    retries=0,
                )
            )
        raw[name + "_hit"] = np.stack(all_hits)
        raw[name + "_steps"] = np.stack(all_steps)
    np.savez_compressed(out / "draws.npz", **raw)
    write_rows(out / "paired.csv", pairs)
    write_rows(out / "costs.csv", costs)
    return {k: digest(out / k) for k in ("paired.csv", "draws.npz")}
