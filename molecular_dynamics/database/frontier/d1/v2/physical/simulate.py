"""Replay an additional frozen D1 arm, using exactly the v1 all-atom physics."""

import argparse
import json
import os
import platform
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime
from multiprocessing import get_context
from pathlib import Path
from resource import RUSAGE_CHILDREN, getrusage

import numpy as np

from ...v1.rebuild import replay as v1

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[5]
V1 = HERE.parents[1] / "v1"
FIRST = "2026-12-29-D1-001"
ARCHIVE = V1 / "rebuild" / FIRST
OLD = V1 / "runs" / FIRST
DOMAINS = v1.DOMAINS
COUNT = v1.COUNT
sha = v1.digest


def frozen(run):
    info = json.loads((run / "freeze.json").read_text())
    if "predictions_sha256" not in info:
        return v1.frozen(run)
    path = run / "predictions.npz"
    if sha(path) != info["predictions_sha256"]:
        raise ValueError("Frozen v2 prediction checksum mismatch")
    return path, info["predictions_sha256"]


def rows_for_domain(job):
    d, group, pred = job
    t = v1.clock()
    inputs = v1.prepare(d)
    template, ca = inputs[:2]
    if pred.shape != (COUNT, len(ca), 3) or not np.isfinite(pred).all():
        raise ValueError("Bad input coordinates")
    logs = [dict(domain=d, stage="prepare", status="ok", **v1.elapsed(t))]
    arrays = {d + "__indices": ca}
    for stage in v1.STAGES:
        size = len(ca if stage == "ca" else template)
        arrays[f"{d}__{group}__{stage}"] = np.full((COUNT, size, 3), np.nan)
    for i in range(COUNT):
        seed = 70001 + DOMAINS.index(d) * 100 + i
        tag = dict(
            domain=d,
            group=group,
            model_seed=17,
            frame=i,
            integrator_seed=seed,
            velocity_seed=seed + 100000,
        )
        t = v1.clock()
        try:
            v1.one(inputs, pred[i].astype(float), seed, arrays, tag, logs)
        except Exception as exc:
            logs.append(
                dict(**tag, stage="setup", status="failed", error=str(exc), **v1.elapsed(t))
            )
        print(d, group, i, logs[-1]["status"], flush=True)
    return logs, arrays


def inputs():
    files = [
        Path(__file__),
        Path(v1.__file__),
        v1.INTERNAL / "system_md.py",
        *(v1.DATA / f"{d}.{ext}" for d in DOMAINS for ext in ("pdb", "bonds")),
    ]
    return {str(p.relative_to(ROOT)): sha(p) for p in files}


def simulate(run, group, out, workers):
    import openmm as mm

    if mm.__version__ != "8.3.1" or not 1 <= workers <= 4:
        raise ValueError("Use the v1 OpenMM version and at most four CPU workers")
    start = v1.clock()
    before = getrusage(RUSAGE_CHILDREN)
    now = datetime.now().astimezone().isoformat()
    source = inputs()
    path, freeze = frozen(run)
    with np.load(path, allow_pickle=False) as z:
        jobs = []
        for n in (4, 3, 1, 2, 0):
            domain = DOMAINS[n]
            pred = z[f"{domain}__{group}__17"]
            if pred.shape[0] != 32:
                raise ValueError("Expected 32 generated frames")
            jobs.append((domain, group, pred[:COUNT].copy()))
    out.mkdir(parents=True, exist_ok=False)
    arrays, logs = {}, []
    with ProcessPoolExecutor(workers, mp_context=get_context("spawn")) as pool:
        for rows, coordinates in pool.map(rows_for_domain, jobs):
            arrays.update(coordinates)
            logs.extend(rows)
    after = getrusage(RUSAGE_CHILDREN)
    if inputs() != source or frozen(run)[1] != freeze:
        raise ValueError("Input changed during execution")
    v1.table(out / "stages.csv", logs)
    np.savez_compressed(out / "all_atom.npz", **arrays)
    completed = [r for r in logs if r["stage"] == "md" and r["status"] == "ok"]
    failures = [r for r in logs if r["status"] == "failed"]
    if len(completed) + len(failures) != len(DOMAINS) * COUNT:
        raise ValueError("Missing start")
    manifest = dict(
        group=group,
        run=run.name,
        started=now,
        source_sha256=source,
        frozen_predictions_sha256=freeze,
        openmm=mm.__version__,
        numpy=np.__version__,
        python=platform.python_version(),
        platform=platform.platform(),
        workers=workers,
        threads_per_context=1,
        device="CPU",
        coordinates="nm",
        md_completed=len(completed),
        failures=len(failures),
        md_valid=sum(r["ca_valid"] and not r["geometry_alert"] for r in completed),
        files={name: sha(out / name) for name in ("all_atom.npz", "stages.csv")},
        all_workers_cpu_s=after.ru_utime + after.ru_stime - before.ru_utime - before.ru_stime,
        parent=v1.elapsed(start),
    )
    with (out / "manifest.json").open("x") as stream:
        print(json.dumps(manifest, indent=2), file=stream)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", type=Path)
    parser.add_argument("group")
    parser.add_argument("out", type=Path)
    parser.add_argument("--workers", type=int, default=4, choices=range(1, 5))
    args = parser.parse_args()
    for key in ("OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "OMP_NUM_THREADS"):
        os.environ[key] = "1"
    simulate(args.run, args.group, args.out, args.workers)
