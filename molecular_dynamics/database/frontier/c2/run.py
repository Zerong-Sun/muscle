"""Run the prespecified C2 experiment. Create only new result directories."""

import argparse
import csv
import json
import os
import platform
import subprocess
import sys
import time
from pathlib import Path

import engine as e
import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq

pa.set_cpu_count(1)
pa.set_io_thread_count(1)


def now():
    return np.array([time.perf_counter(), time.process_time()])


def table(out, name, rows):
    with (out / name).open("x", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def save_parquet(path, columns):
    t = pa.table(columns)
    pq.write_table(
        t,
        path,
        compression="zstd",
        compression_level=7,
        row_group_size=65536,
        write_statistics=True,
    )
    if not pq.read_table(path, use_threads=False).equals(t):
        raise ArithmeticError("parquet roundtrip")


def trace(h, arm, meta, records, w, trace_mode):
    n = len(records)
    blocks = np.arange(n) if trace_mode == 2 else np.r_[0:16, n - 16 : n]
    cols = dict(
        height=np.full(len(blocks) * e.N, h, np.uint8),
        arm=np.full(len(blocks) * e.N, arm, np.uint8),
        rep=np.zeros(len(blocks) * e.N, np.uint8),
        block=np.repeat(blocks.astype(np.uint16), e.N),
        slot=np.tile(np.arange(e.N, dtype=np.uint8), len(blocks)),
        production=np.repeat(blocks >= meta["warm"] // e.BLOCK, e.N),
    )
    for i, k in enumerate(("start", "after_walk", "root", "hit", "parent", "end")):
        cols[k] = records[blocks, :, i].reshape(-1)
    for i, k in enumerate(("weight_in", "weight_out")):
        cols[k] = w[blocks, :, i].reshape(-1)
    return cols


def generate(out):
    e.check_plan()
    if not out.resolve().is_relative_to(e.HERE):
        raise ValueError("results must remain inside C2")
    out.mkdir(parents=True, exist_ok=False)
    log = []
    regimes = []
    traces = []
    rows = []
    curves = []
    ancestry = []
    policies = []
    t = now()

    def cost(stage, start):
        wall, cpu = now() - start
        log.append(dict(stage=stage, wall_s=wall, cpu_s=cpu))

    with e.compiled() as dll:
        cost("compile", t)
        tt = now()
        models = {h: e.model(h) for h in e.HEIGHTS}
        regimes = [e.truth(h) for h in e.HEIGHTS]
        cost("reference", tt)
        # Rotate arm order to distribute transient load across complete replicates.
        for rep in range(e.REPEATS):
            for h in e.HEIGHTS:
                for j in range(len(e.NAMES)):
                    arm = (j + rep) % len(e.NAMES)
                    mode = (2 if e.NAMES[arm] == "pilot" else 1) if rep == 0 else 0
                    t1 = now()
                    meta, flux, roots, bins, priority, rec, w = e.sample(
                        dll, models[h], h, arm, rep, mode
                    )
                    wall, cpu = now() - t1
                    rows.append(dict(**meta, wall_s=wall, cpu_s=cpu))
                    tt = now()
                    if mode:
                        traces.append(trace(h, arm, meta, rec, w, mode))
                    curves.append(flux.copy())
                    ancestry.append(roots)
                    policies.append((bins, priority))
                    if meta["trial_ticks"] + meta["steps"] != e.WALK:
                        raise ArithmeticError("budget")
            if rep % 8 == 7 or rep == 0:
                print(rep + 1, "repeats", round((now() - t)[0], 2), "s", flush=True)
    cost("through_walks", t)
    tt = now()
    table(out, "truth.csv", regimes)
    table(out, "runs.csv", rows)
    table(out, "methods.csv", [dict(arm=i, method=name) for i, name in enumerate(e.NAMES)])
    save_parquet(
        out / "lineage.parquet", {k: np.concatenate([x[k] for x in traces]) for k in traces[0]}
    )
    save_parquet(
        out / "families.parquet",
        dict(
            run=np.repeat(np.arange(len(rows), dtype=np.int16), e.N),
            root=np.tile(np.arange(e.N, dtype=np.uint8), len(rows)),
            arrived=np.asarray(ancestry).ravel(),
        ),
    )
    save_parquet(
        out / "policy.parquet",
        dict(
            run=np.repeat(np.arange(len(rows), dtype=np.int16), e.S),
            state=np.tile(np.arange(e.S, dtype=np.uint8), len(rows)),
            bin=np.concatenate([x[0] for x in policies]),
            priority=np.concatenate([x[1] for x in policies]),
        ),
    )
    save_parquet(
        out / "blocks.parquet",
        dict(
            run=np.repeat(np.arange(len(rows), dtype=np.int16), [len(x) for x in curves]),
            block=np.concatenate([np.arange(len(x), dtype=np.int16) for x in curves]),
            weight=np.concatenate(curves),
        ),
    )
    cost("archive_roundtrip", tt)
    cost("generation_total", t)
    table(out, "costs.csv", log)
    receipt = dict(
        python=sys.version,
        system=platform.platform(),
        numpy=np.__version__,
        pyarrow=pa.__version__,
        compiler=subprocess.check_output(["cc", "--version"], text=True).splitlines()[0],
        channels=["init", "motion", "recycle", "phase", "training"],
        code={
            name: e.digest(e.HERE / name)
            for name in ("engine.py", "walk.c", "run.py", "PROTOCOL.md")
        },
        outputs={p.name: e.digest(p) for p in sorted(out.iterdir())},
        env={
            k: os.environ.get(k)
            for k in (
                "VECLIB_MAXIMUM_THREADS",
                "OMP_NUM_THREADS",
                "OPENBLAS_NUM_THREADS",
                "MKL_NUM_THREADS",
            )
        },
    )
    (out / "manifest.json").write_text(json.dumps(receipt, indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=e.HERE / "results" / e.STAMP)
    generate(parser.parse_args().out)
