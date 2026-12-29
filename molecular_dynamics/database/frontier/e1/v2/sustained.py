"""K03. Repeat the selected K02 arm over 50 ps with four untouched, counterbalanced seeds."""

import json
import os
import subprocess
import sys
import time
from pathlib import Path
from threading import Event, Thread

from batch import MD, ROOT, digest, observe, stamp
from sweep import run as kernel

SEEDS = (54101, 54102, 54103, 54104)
STEPS = 25000
STRIDE = 250


def jobs(winner):
    assert winner in kernel.ARMS and winner not in ("stock", "v16")
    for i, seed in enumerate(SEEDS):
        for arm in ["v16", winner][:: (-1) ** (i % 2)]:
            yield dict(seed=seed, arm=arm, steps=STEPS, stride=STRIDE)


def main(out, selection, build, thermal):
    import numpy as np

    out.mkdir()
    winner = json.loads((selection / "selection.json").read_text())["winner"]
    assert kernel.signatures(build) == json.loads((selection / "setup.json").read_text())
    plan = dict(
        winner=winner,
        jobs=list(jobs(winner)),
        source=digest(Path(__file__)),
        kernel=digest(ROOT / "sweep/run.py"),
        setup=digest(selection / "setup.json"),
        start=stamp(),
    )
    kernel.dump(out / "plan.json", plan)
    stop, ready = Event(), Event()
    watch = Thread(target=observe, args=(out / "load.jsonl", thermal, stop, ready), daemon=True)
    watch.start()
    try:
        assert ready.wait(10)
        with (out / "process.jsonl").open("x") as f:
            for slot, job in enumerate(plan["jobs"]):
                dest = out / f"{slot:03d}"
                dest.mkdir()
                arm = job["arm"]
                env = {
                    k: os.environ[k]
                    for k in ("HOME", "USER", "TMPDIR", "PATH", "LANG")
                    if k in os.environ
                }
                env.update(
                    GMX_INC=os.getenv("GMX_INC", "/opt/homebrew/share/gromacs/top"),
                    OMP_NUM_THREADS="1",
                    VECLIB_MAXIMUM_THREADS="1",
                    OPENBLAS_NUM_THREADS="1",
                    **kernel.settings(arm, build),
                )
                with (dest / "log.txt").open("x") as log:
                    start = stamp()
                    t = time.perf_counter()
                    rc = subprocess.run(
                        [sys.executable, "-B", __file__, "worker", dest, arm, str(job["seed"])],
                        env=env,
                        cwd=dest,
                        stdout=log,
                        stderr=log,
                    ).returncode
                    wall = time.perf_counter() - t
                print(
                    json.dumps(dict(slot=slot, start=start, end=stamp(), wall_s=wall, rc=rc)),
                    file=f,
                    flush=True,
                )
                print(slot, job, wall, rc, flush=True)
                if rc:
                    raise RuntimeError((dest / "log.txt").read_text()[-800:])
                info = json.loads((dest / "record.json").read_text())
                file = dest / "xyz.npy"
                assert digest(file) == info["xyz_sha"]
                arr = np.load(file, allow_pickle=False)
                ca = json.loads((MD / "gpu/results/v1/system.json").read_text())["ca"]
                assert np.isfinite(arr).all() and arr.shape == (101, 8867, 3)
                np.savez_compressed(
                    dest / "ca.npz", xyz=arr[:, ca], bytes_written=file.stat().st_size
                )
    finally:
        stop.set()
        watch.join()


if __name__ == "__main__":
    if sys.argv[1] == "worker":
        kernel.STEPS = STEPS
        kernel.STRIDE = STRIDE
        kernel.worker(Path(sys.argv[2]), "sustained", sys.argv[3], int(sys.argv[4]))
    else:
        main(*[Path(p).resolve() for p in sys.argv[1:]])
