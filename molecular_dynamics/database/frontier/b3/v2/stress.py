"""Extended post-hoc check of independently reached or long-tail candidates."""

import json
import subprocess
import sys
import tempfile
import time
from pathlib import Path

import numpy as np
from stage import OLD, V2, make


def main(folder, out):
    with tempfile.TemporaryDirectory() as td:
        stage = Path(td)
        make(stage, "local", False)
        sys.path[:0] = [str(stage), str(OLD)]
        from model import Geometry, load_kernel, propagate, rms
        from readback import read
        from search import CXX, digest, table

        kernel = stage / "kernel.so"
        subprocess.run([*CXX, str(stage / "propagate.cpp"), "-o", str(kernel)], check=True)
        lib = load_kernel(kernel)
        out.mkdir()
        log = []
        summary = []
        snapshots = {}
        selections = []
        for p in ("dev", "hold"):
            run = folder / f"{p}-local"
            source = OLD / "panel" if p == "dev" else V2 / "heldout"
            # No hidden coordinates read when selecting or simulating.
            candidates = {}
            for r in read(run / "scores/validation.csv"):
                if r["local_round"]:
                    candidates.setdefault(
                        (r["run"], int(r["root"])), (int(r["node"]), "distinct_roots")
                    )
            late = {
                r["basin"]
                for r in read(run / "extended/challenge.csv")
                if r["steps"] == "1600" and r["gate"] == "pass"
            }
            for r in read(run / "extended/costs.csv"):
                if r["basin"] in late:
                    candidates.setdefault(
                        (r["source"], r["basin"]), (int(r["node"]), "late_window")
                    )
            for (job, _), (k, reason) in candidates.items():
                case = job.split("_")[0]
                a = np.load(source / "public" / f"{case}.npy")
                g = Geometry(a)
                with np.load(run / "predictions" / f"{job}_{k // 8 + 1}.npz") as f:
                    center = a + f["traces"][k % 8, -1] / 10000
                prefix = dict(panel=p, run=job, node=k, reason=reason)
                selections.append(prefix)
                for i in range(8):
                    seed = 85200 + 10 * len(selections) + i
                    rng = np.random.default_rng(seed)
                    tick = time.perf_counter()
                    c = time.process_time()
                    trace, _ = propagate(
                        lib, a, center, rng.normal(size=a.shape), rng.normal(size=(3200, *a.shape))
                    )
                    vals = np.rint((trace - a) * 10000)
                    assert abs(vals).max() <= 32767
                    snapshots[str(seed)] = vals.astype("i2")
                    xyz = a + vals / 10000
                    checks = []
                    for steps in range(160, 3201, 160):
                        tail = xyz[steps // 32 - 3 : steps // 32]
                        code = g.gate(tail, center)
                        checks.append(code == "pass")
                        log.append(
                            dict(
                                **prefix,
                                seed=seed,
                                steps=steps,
                                gate=code,
                                exit_nm=float(rms(tail[-1], a)),
                                center_nm=float(rms(tail[-1], center)),
                            )
                        )
                    summary.append(
                        dict(
                            **prefix,
                            seed=seed,
                            steps=3200,
                            pass160=int(checks[0]),
                            pass1600=int(checks[9]),
                            pass3200=int(checks[-1]),
                            every_window=int(all(checks)),
                            cpu_s=time.process_time() - c,
                            wall_s=time.perf_counter() - tick,
                        )
                    )
        table(out / "costs.csv", summary)
        table(out / "windows.csv", log)
        np.savez_compressed(out / "traces.npz", **snapshots)
        lock = dict(
            code=digest(Path(__file__)),
            model=digest(stage / "model.py"),
            kernel=digest(stage / "propagate.cpp"),
            files={p.name: digest(p) for p in sorted(out.iterdir())},
        )
        (out / "freeze.json").write_text(json.dumps(lock, indent=2) + "\n")
        print("frozen", digest(out / "freeze.json"))


if __name__ == "__main__":
    main(*map(Path, sys.argv[1:]))
