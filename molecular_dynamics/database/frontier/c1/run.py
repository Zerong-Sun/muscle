"""Run C1 on a single CPU thread; all paths must stay inside c1."""
import os
import time

EPOCH = time.perf_counter()
CPU0 = time.process_time()
for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS",
            "NUMEXPR_NUM_THREADS", "OMP_NUM_THREADS", "ARROW_NUM_THREADS"):
    os.environ[key] = "1"

import argparse
import csv
import hashlib
import json
import platform
import sys
from datetime import datetime
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq

import kernels as k
from reference import audit

pa.set_cpu_count(1)
pa.set_io_thread_count(1)
HERE = Path(__file__).resolve().parent


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def write(path, rows):
    with path.open("x", newline="") as f:
        out = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        out.writeheader()
        out.writerows(rows)


def dump(path, content):
    with path.open("x") as f:
        json.dump(content, f, sort_keys=True, indent=2, allow_nan=False)
        f.write("\n")


def stamp():
    return datetime.now().astimezone().isoformat(timespec="seconds")


def frame(m, name, rep, z, w):
    n = len(z)
    chain = np.arange(n, dtype=np.int32) % k.WALKERS if name in k.CHAINS else np.full(n, -1, np.int32)
    return pa.table(dict(m=np.full(n, m, np.int8), method=[name] * n,
                         rep=np.full(n, rep, np.int16), sample=np.arange(n, dtype=np.int32),
                         chain=chain, z=z, x=k.position(z), weight=w))


def digest(z, w):
    return hashlib.sha256(z.tobytes() + w.tobytes()).hexdigest()


def one(m, name, n, rep, path):
    wall, cpu = time.perf_counter(), time.process_time()
    z, w, counts, stages = k.sample(name, m, n, rep)
    generated = time.perf_counter()
    tab = frame(m, name, rep, z, w)
    pq.write_table(tab, path, compression="zstd", use_dictionary=["method", "chain"])
    nbytes = path.stat().st_size
    check = pq.read_table(path, use_threads=False, pre_buffer=False)
    if not tab.equals(check):
        raise ValueError("Parquet readback failed")
    path.unlink()
    loaded = time.perf_counter()
    a, b = (check[key].to_numpy() for key in ("z", "weight"))
    if not (np.isfinite(a).all() and np.isfinite(b).all() and (b >= 0).all()
            and abs(b.sum() - 1) < 1e-12):
        raise ValueError("weight or position outside protocol")
    diag = k.diagnose(name, m, a, b)
    common = dict(m=m, method=name, n=n, rep=rep)
    row = dict(**common, **counts, **diag, bytes=nbytes, output_sha=digest(a, b),
               generate_s=generated-wall, io_s=loaded-generated,
               validation_s=time.perf_counter()-loaded,
               wall_s=time.perf_counter()-wall, cpu_s=time.process_time()-cpu)
    return row, [dict(**common, **s) for s in stages], tab


def main(folder):
    if folder.parent != HERE or folder.exists():
        raise ValueError("use a new directory name under c1")
    protocol = (HERE / "frozen.txt").read_text().splitlines()[1].split()[0]
    assert sha(HERE / "PROTOCOL.md") == protocol
    folder.mkdir()
    inputs = {s: sha(HERE / s) for s in ("run.py", "kernels.py", "reference.py",
                                        "PROTOCOL.md", "frozen.txt")}
    config = dict(start=stamp(), inputs=inputs, python=sys.version, numpy=np.__version__,
                  pyarrow=pa.__version__, platform=platform.platform(), threads=pa.cpu_count(),
                  root=k.ROOT, reps=k.REPS, budgets=k.BUDGETS, methods=k.METHODS, systems=k.SYSTEMS)
    dump(folder / "plan.json", config)
    # Warm up Arrow once. No proposals or test results participate.
    run_path = folder / "temporary.parquet"
    pq.write_table(pa.table({"init": [1.]}), run_path)
    pq.read_table(run_path, use_threads=False, pre_buffer=False)
    run_path.unlink()
    ready, ready_cpu = time.perf_counter(), time.process_time()
    answers, balance, overlap = audit()
    write(folder / "answers.csv", answers)
    write(folder / "balance.csv", balance)
    write(folder / "overlap.csv", overlap)
    ref_wall, ref_cpu = time.perf_counter()-ready, time.process_time()-ready_cpu
    rows, stages, keep = [], [], []
    rng = np.random.default_rng(k.ROOT + 1)
    tasks = [(m, n, rep) for m in k.SYSTEMS for n in k.BUDGETS for rep in range(k.REPS)]
    rng.shuffle(tasks)
    for m, n, rep in tasks:
        for method in rng.permutation(k.METHODS).tolist():
            row, detail, tab = one(m, method, n, rep, run_path)
            rows.append(row)
            stages.extend(detail)
            if rep == 0 and n == max(k.BUDGETS):
                keep.append(tab)
        if len(rows) % (len(k.METHODS) * 32) == 0:
            print(stamp(), "completed", len(rows), flush=True)
    archive_start = time.perf_counter()
    write(folder / "runs.csv", rows)
    write(folder / "stages.csv", stages)
    pq.write_table(pa.concat_tables(keep), folder / "weights.parquet", compression="zstd",
                   use_dictionary=["method", "chain"])
    for name, value in inputs.items():
        if sha(HERE / name) != value:
            raise ValueError(f"changed during run: {name}")
    totals = {f.name: sha(f) for f in folder.iterdir() if f.is_file()}
    dump(folder / "manifest.json", dict(outputs=totals, jobs=len(rows), finished=stamp(),
         setup_wall_s=ready-EPOCH, setup_cpu_s=ready_cpu-CPU0, reference_wall_s=ref_wall,
         reference_cpu_s=ref_cpu, archive_wall_s=time.perf_counter()-archive_start,
         summed_job_wall_s=sum(r["wall_s"] for r in rows),
         summed_job_cpu_s=sum(r["cpu_s"] for r in rows), bytes=sum(r["bytes"] for r in rows),
         total_wall_s=time.perf_counter()-EPOCH, total_cpu_s=time.process_time()-CPU0))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("name")
    main((HERE / parser.parse_args().name).resolve())
