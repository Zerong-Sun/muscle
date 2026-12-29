"""K04. An AB/BA 1 ns process benchmark of V16 and the K02 challenger with state readouts."""

import json
import os
import subprocess
import sys
import time
from pathlib import Path
from threading import Event, Thread

from batch import MD, ROOT, digest, observe, stamp
from sweep import run as kernel

SEEDS = (101, 202)


def jobs(winner):
    assert winner in kernel.ARMS and winner not in ("stock", "v16")
    for slot, seed in enumerate(SEEDS):
        for engine in ["v16", winner][:: (-1) ** slot]:
            yield dict(engine=engine, seed=seed, steps=500000, stride=250)


def worker(dest, engine, seed):
    import numpy as np
    import explicit

    t = time.perf_counter()
    ctx, it, props = kernel.context(engine)
    system = ctx.getSystem()
    a, b, r = zip(
        *(system.getConstraintParameters(i) for i in range(system.getNumConstraints())), strict=True
    )
    bonds = np.array(a), np.array(b), np.array([x._value for x in r])
    setup = time.perf_counter() - t
    explicit.LONG_PS = 1000
    t = time.perf_counter()
    explicit.trace(dest, seed, ctx, it, bonds)
    kernel.dump(
        dest / "record.json",
        dict(engine=engine, seed=seed, props=props, setup_s=setup, trace_s=time.perf_counter() - t),
    )


def launch(out, selection, build, thermal):
    out.mkdir()
    winner = json.loads((selection / "selection.json").read_text())["winner"]
    assert kernel.signatures(build) == json.loads((selection / "setup.json").read_text())
    sources = [
        Path(__file__),
        ROOT / "sweep/run.py",
        ROOT.parent / "v1/explicit.py",
        ROOT.parent / "v1/worker.py",
        MD / "gpu/results/v1/system.json",
        *[MD / f"gpu/diagnosis/results/v2/initial_{s}.npz" for s in SEEDS],
    ]
    plan = dict(
        winner=winner,
        jobs=list(jobs(winner)),
        start=stamp(),
        setup=digest(selection / "setup.json"),
        sources={str(p.relative_to(MD)): digest(p) for p in sources},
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
                arm = job["engine"]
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
                assert len((dest / "trace.csv").read_text().splitlines()) == 2002
    finally:
        stop.set()
        watch.join()


if __name__ == "__main__":
    if sys.argv[1] == "worker":
        worker(Path(sys.argv[2]), sys.argv[3], int(sys.argv[4]))
    else:
        launch(*[Path(p).resolve() for p in sys.argv[1:]])
