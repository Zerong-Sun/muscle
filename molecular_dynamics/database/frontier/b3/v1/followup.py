"""Exploratory audit outside primary budgets. Reads public A and stored coordinates."""

import subprocess
import sys
import tempfile
import time
from pathlib import Path

import numpy as np
from model import WIDTH, Geometry, load_kernel, propagate, rms
from readback import read
from search import CXX, HERE, table


def extend(run, panel, out):
    # One point per repeated probe neighborhood, in fixed frontier file order.
    out.mkdir(parents=True, exist_ok=False)
    trials, metrics, archive = [], [], {}
    with tempfile.TemporaryDirectory() as td:
        kernel = Path(td) / "kernel.so"
        subprocess.run([*CXX, str(HERE / "propagate.cpp"), "-o", str(kernel)], check=True)
        lib = load_kernel(kernel)
        for task in sorted((panel / "public").glob("*.npy")):
            a = np.load(task)
            g = Geometry(a)
            previous = []
            for record in read(run / "frontier.csv"):
                if record["case"] != task.stem or not int(record["witness_seeds"] or 0):
                    continue
                with np.load(run / record["xyz_file"]) as f:
                    center = a + f["traces"][int(record["trace_row"]), -1] / 10000
                if any(rms(center, x) <= WIDTH for x in previous):
                    continue
                previous.append(center)
                basin = f"{task.stem}_{len(previous)}"
                for seed in range(64001, 64005):
                    cpu, wall = time.process_time(), time.perf_counter()
                    rng = np.random.default_rng([seed, int(task.stem[1:]), len(previous)])
                    xyz, _ = propagate(
                        lib, a, center, rng.normal(size=a.shape), rng.normal(size=(1600, *a.shape))
                    )
                    rel = np.rint((xyz - a) * 10000)
                    if abs(rel).max() > 32767:
                        raise ValueError("range")
                    archive[f"{basin}_{seed}"] = rel.astype(np.int16)
                    xyz = a + rel / 10000
                    for step in (160, 320, 640, 960, 1280, 1600):
                        tail = xyz[step // 32 - 3 : step // 32]
                        gate = g.gate(tail, center)
                        metrics.append(
                            dict(
                                basin=basin,
                                seed=seed,
                                steps=step,
                                gate=gate,
                                A_rmsd_nm=rms(tail[-1], a),
                                center_rmsd_nm=rms(tail[-1], center),
                            )
                        )
                    trials.append(
                        dict(
                            basin=basin,
                            seed=seed,
                            source=record["run"],
                            node=record["node"],
                            steps=1600,
                            wall_s=time.perf_counter() - wall,
                            cpu_s=time.process_time() - cpu,
                        )
                    )
    if trials:
        table(out / "costs.csv", trials)
        table(out / "challenge.csv", metrics)
        np.savez_compressed(out / "traces.npz", **archive)
    else:
        (out / "empty.txt").write_text("No probe satisfied the held-out recurrence test.\n")


if __name__ == "__main__":
    extend(Path(sys.argv[1]), HERE / sys.argv[2], Path(sys.argv[3]))
