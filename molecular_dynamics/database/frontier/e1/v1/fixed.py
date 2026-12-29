"""S03. Isolate minimizer variability using a single pre-thermal coordinate per system."""

import json
from pathlib import Path
import subprocess
import sys
from threading import Event, Thread
from time import perf_counter as clock

from campaign import HERE, MD, PLAN, digest, environment, observe, schedule, stamp


def fixed_worker(dest, name, mode, seeds):
    from concurrent.futures import ThreadPoolExecutor
    from worker import domain, new_context, mm, np, save, simulate

    cfg = PLAN["S01"]
    t = clock()
    system, x = domain(name)
    fixed = dest.parent / (name + ".npz")
    if mode == "freeze":
        ctx, it, props = new_context(system, 40100, cfg)
        ctx.setPositions(x)
        ctx.applyConstraints(1e-6)
        mm.LocalEnergyMinimizer.minimize(ctx, 50.0, 30)
        ctx.applyConstraints(1e-6)
        x = ctx.getState(positions=True).getPositions(asNumpy=True)._value
        save(fixed, x)
        return
    with np.load(fixed) as frozen:
        x = frozen["xyz"].astype(float)
    i, j, r = zip(*(system.getConstraintParameters(a) for a in range(system.getNumConstraints())))
    bonds = np.array(i), np.array(j), np.array([d._value for d in r])
    np.savez(dest / "constraints.npz", i=bonds[0], j=bonds[1], r=bonds[2])
    dof = 3 * len(x) - len(i) - 3
    setup = clock() - t
    records, futures = [], []
    with ThreadPoolExecutor(1) as writer:
        for seed in seeds:
            t = clock()
            ctx, it, props = new_context(system, seed, cfg)
            ctx.setPositions(x)
            reset = clock() - t
            xyz, row = simulate(ctx, it, seed, cfg, True, bonds, dof)
            row["reset_s"] = reset
            target = dest / f"{seed}.npz"
            if mode == "cache":
                futures.append(writer.submit(save, target, xyz))
            else:
                row["write_s"] = save(target, xyz)
            records.append(row)
            del ctx, it
        t = clock()
        for row, future in zip(records, futures):
            row["write_s"] = future.result()
        drain = clock() - t
    meta = dict(
        domain=name,
        mode=mode,
        n=len(x),
        engine=mm.__version__,
        platform=props,
        build=mm.version.git_revision,
        setup_s=setup,
        prepare_s=0.0,
        drain_s=drain,
        replicas=records,
    )
    (dest / "meta.json").write_text(json.dumps(meta, indent=2, allow_nan=False) + "\n")


def jobs():
    for job in schedule("S01"):
        yield job
        if job["mode"] == "cold" and job["seeds"][0] % 2:
            yield dict(job, mode="repeat")


def main(out, thermal):
    out.mkdir(parents=True)
    files = [
        HERE / f for f in ("worker.py", "campaign.py", "protocol.json", "thermal.m", "fixed.py")
    ]
    files += sorted((HERE / "inputs").glob("*"))
    record = dict(
        stage="S03",
        start=stamp(),
        python=sys.version.split()[0],
        sources={str(p.relative_to(MD)): digest(p) for p in files},
        jobs=list(jobs()),
    )
    (out / "plan.json").write_text(json.dumps(record, indent=2) + "\n")
    stop, ready = Event(), Event()
    thread = Thread(target=observe, args=(out / "load.jsonl", thermal, stop, ready), daemon=True)
    thread.start()

    def launch(dest, name, mode, seeds):
        cmd = [
            sys.executable,
            "-B",
            str(HERE / "fixed.py"),
            "worker",
            str(dest),
            name,
            mode,
            *map(str, seeds),
        ]
        with (dest / "log.txt").open("x") as log:
            start = stamp()
            t = clock()
            p = subprocess.run(cmd, env=environment("stock", None), stdout=log, stderr=log)
            wall = clock() - t
        print(dest.name, name, mode, round(wall, 3), flush=True)
        return dict(start=start, end=stamp(), wall_s=wall, rc=p.returncode)

    try:
        assert ready.wait(10)
        with (out / "freeze.jsonl").open("x") as prep:
            for name in PLAN["domains"]:
                dest = out / name
                dest.mkdir()
                result = launch(dest, name, "freeze", [])
                assert result["rc"] == 0
                print(
                    json.dumps(dict(domain=name, sha=digest(out / (name + ".npz")), **result)),
                    file=prep,
                    flush=True,
                )
        with (out / "process.jsonl").open("x") as ledger:
            for slot, job in enumerate(record["jobs"]):
                dest = out / f"{slot:03d}"
                dest.mkdir()
                result = launch(dest, job["domain"], job["mode"], job["seeds"])
                print(json.dumps(dict(slot=slot, **result)), file=ledger, flush=True)
                assert result["rc"] == 0
    finally:
        stop.set()
        thread.join()


if __name__ == "__main__":
    if sys.argv[1] == "worker":
        fixed_worker(Path(sys.argv[2]), sys.argv[3], sys.argv[4], list(map(int, sys.argv[5:])))
    else:
        main(Path(sys.argv[1]).resolve(), Path(sys.argv[2]).resolve())
