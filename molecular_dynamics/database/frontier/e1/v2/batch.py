"""Precommitted replica and bucket experiments. Workers never read evaluation data."""

import json
import os
import resource
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from threading import Event, Thread
from time import perf_counter as clock

ROOT = Path(__file__).resolve().parent
V1 = ROOT.parent / "v1"
sys.path.insert(0, str(V1))
from campaign import MD, PLAN, digest, environment, observe, stamp  # noqa: E402

CONFIG = json.loads((ROOT / "protocol.json").read_text())
NAMES = sorted(PLAN["domains"], key=PLAN["domains"].get)
VILLIN = "villin"


def buckets(mode):
    if mode == "mixed":
        return [[NAMES[i] for i in g] for g in CONFIG["control_mix"]]
    if mode in ("cold", "topology", "reference", "freeze"):
        return [[n] for n in NAMES]
    lo = 0
    groups = []
    for hi in CONFIG["buckets_max_atoms"]:
        groups.append([k for k in NAMES if lo < PLAN["domains"][k] <= hi])
        lo = hi
    assert sorted(sum(groups, [])) == sorted(NAMES)
    return groups


def jobs(stage):
    if stage == "F01":
        for name in NAMES:
            yield dict(block=1, engine="stock", mode="freeze", group=[name], tasks=[])
        return
    cfg = CONFIG[stage]
    explicit = stage == "X04"
    for r in range(cfg["blocks"]):
        engines = cfg.get("engines", ["stock"])
        for k, engine in enumerate(engines[:: (-1) ** r]):
            seq = cfg["arms"]
            shift = k if explicit and not r else (len(engines) - 1 - k if explicit else 0)
            for mode in (seq[shift:] + seq[:shift])[:: (-1) ** r]:
                for group in ([[VILLIN]] if explicit else buckets(mode))[:: (-1) ** r]:
                    tasks = []
                    for name in group:
                        index = 0 if explicit else NAMES.index(name)
                        base = (
                            cfg["seed"]
                            + (r * (1 if explicit else len(NAMES)) + index) * cfg["replicas"]
                        )
                        tasks.extend([[name, base + j] for j in range(cfg["replicas"])])
                    desc = dict(block=r + 1, engine=engine, mode=mode)
                    if mode in ("cold", "reference"):
                        for task in tasks[:: (-1) ** r]:
                            yield dict(**desc, group=group, tasks=[task])
                    else:
                        yield dict(**desc, group=group, tasks=tasks[:: (-1) ** (r + 1)])


def work(dest, stage, job):
    from stats import DeviceStats, cpu
    from worker import app, domain, fingerprint, mm, new_context, np, save, simulate

    assert mm.__version__ == PLAN["openmm"]
    group = job["group"]
    mode = job["mode"]
    explicit = stage == "X04"
    if stage == "F01":
        import fixed

        return fixed.fixed_worker(dest, group[0], "freeze", [])
    cfg = dict(PLAN["S02" if explicit else "S01"], **CONFIG[stage])
    systems = {}
    t = clock()
    for name in group:
        if explicit:
            sys.path.insert(0, str(MD / "gpu/src"))
            from run import context

            os.chdir(MD / "data/v1")
            ctx, it, props = context()
            system = ctx.getSystem()
            x = app.GromacsGroFile("warm.gro").positions
            ca = json.loads((MD / "gpu/results/v1/system.json").read_text())["ca"]
        else:
            assert "OPENMM_PLUGIN_DIR" not in os.environ
            system, _ = domain(name)
            with np.load(dest.parent / (name + ".npz")) as z:
                x = z["xyz"].astype(float)
            atom = [
                line
                for line in (V1 / "inputs" / (name + ".pdb")).read_text().splitlines()
                if line.startswith(("ATOM", "HETATM"))
            ]
            ca = [i for i, line in enumerate(atom) if line[12:16].strip() == "CA"]
        i, j, d = zip(
            *(system.getConstraintParameters(u) for u in range(system.getNumConstraints())),
            strict=True,
        )
        bonds = np.array(i), np.array(j), np.array([v._value for v in d])
        np.savez(dest / (name + "-constraints.npz"), i=bonds[0], j=bonds[1], r=bonds[2])
        systems[name] = (system, x, bonds, 3 * len(x) - len(i) - 3, ca)
    setup = clock() - t
    t = clock()
    device = DeviceStats() if mode == "gpu" else None
    stats_init = clock() - t
    if device:
        assert device.device == PLAN["device"]
    records = []
    pending = []
    started = clock()
    async_save = mode in ("gpu", "async", "parallel")
    with ThreadPoolExecutor(1) as writer, ThreadPoolExecutor(CONFIG["max_parallel"]) as queue:

        def compute(context, integrator, seed, model):
            return simulate(context, integrator, seed, cfg, not explicit, model[2], model[3])

        def consume(name, seed, reset, when, data):
            xyz, row = data
            t = clock()
            frames = np.ascontiguousarray(xyz[:, systems[name][4]], dtype="<f4")
            contact = device.compute(frames) if device else cpu(frames)
            detail = dict(device.last) if device else {}
            stats = clock() - t
            t = clock()
            outfile = dest / f"{seed}.npz"
            if async_save:
                future = writer.submit(save, outfile, xyz)
                pending.append((row, future))
            else:
                row["write_s"] = save(outfile, xyz)
            np.save(dest / f"{seed}.contacts.npy", contact, allow_pickle=False)
            row.update(
                domain=name,
                reset_s=reset,
                offset_s=when,
                stats_s=stats,
                device_stats=detail,
                contacts_sha=fingerprint(contact),
                submit_and_contact_write_s=clock() - t,
            )
            records.append(row)

        scheduled = []
        for idx, (name, seed) in enumerate(job["tasks"]):
            system, x, bonds, dof, ca = systems[name]
            t = clock()
            if explicit:
                if idx:
                    if mode == "rebuild":
                        ctx.reinitialize(preserveState=False)
                    else:
                        assert mode == "resident"
                        ctx.setTime(0.0)
                        ctx.setStepCount(0)
                        ctx.setPeriodicBoxVectors(*system.getDefaultPeriodicBoxVectors())
                    ctx.setPositions(x)
                    ctx.applyConstraints(1e-6)
            else:
                ctx, it, props = new_context(system, seed, cfg)
                ctx.setPositions(x)
            assert props["DeviceName"] == PLAN["device"] and props["Precision"] == "single"
            reset = clock() - t
            args = name, seed, reset, t - started
            if mode == "parallel":
                scheduled.append((args, queue.submit(compute, ctx, it, seed, systems[name])))
                if len(scheduled) == CONFIG["max_parallel"]:
                    for arg, job_result in scheduled:
                        consume(*arg, job_result.result())
                    scheduled.clear()
            else:
                consume(*args, compute(ctx, it, seed, systems[name]))
            if not explicit:
                del ctx, it
        assert not scheduled
        t = clock()
        for row, future in pending:
            row["write_s"] = future.result()
        drain = clock() - t
    t = clock()
    if device:
        device.close()
    close = clock() - t
    t = clock()
    for row in records:
        seed = row["seed"]
        with np.load(dest / f"{seed}.npz", allow_pickle=False) as arr:
            assert fingerprint(arr["xyz"]) == row["xyz_sha"]
        assert (
            fingerprint(np.load(dest / f"{seed}.contacts.npy", allow_pickle=False))
            == row["contacts_sha"]
        )
    verify = clock() - t
    meta = dict(
        engine=mm.__version__,
        build=mm.version.git_revision,
        platform=props,
        setup_s=setup,
        stats_init_s=stats_init,
        drain_s=drain,
        stats_close_s=close,
        reread_s=verify,
        replicas=records,
    )
    (dest / "meta.json").write_text(json.dumps(meta, indent=1, allow_nan=False) + "\n")


def child_cpu():
    v = resource.getrusage(resource.RUSAGE_CHILDREN)
    return v.ru_utime + v.ru_stime


def main(stage, out, thermal, build, frozen):
    out.mkdir(parents=True)
    os.chdir(out)
    files = [
        ROOT / "batch.py",
        ROOT / "protocol.json",
        ROOT / "stats/__init__.py",
        ROOT / "stats/contacts.cl",
        *[V1 / f for f in ("fixed.py", "worker.py", "campaign.py", "thermal.m", "protocol.json")],
        *sorted((V1 / "inputs").glob("*")),
    ]
    inputs = {}
    plugins = {}
    if stage == "X04":
        files += [
            MD / "gpu/src/run.py",
            MD / "gpu/results/v1/system.json",
            *[
                MD / "data/v1" / f
                for f in ("warm.gro", "topol.top", "topol_Protein.itp", "topol_Other2.itp")
            ],
        ]
        plugins = {
            f: digest(build / f)
            for f in (
                "testg/libOpenMMOpenCL.dylib",
                "tileplugin/libOpenMMOpenCL.dylib",
                "rect/green.bin",
            )
        }
    elif stage != "F01":
        for name in NAMES:
            file = name + ".npz"
            (out / file).write_bytes((frozen / file).read_bytes())
            inputs[file] = digest(out / file)
    plan = dict(
        stage=stage,
        start=stamp(),
        python=sys.version.split()[0],
        jobs=list(jobs(stage)),
        plugins=plugins,
        inputs=inputs,
        sources={str(p.relative_to(MD)): digest(p) for p in files},
    )
    (out / "plan.json").write_text(json.dumps(plan, indent=2) + "\n")
    stop, ready = Event(), Event()
    watch = Thread(target=observe, args=(out / "load.jsonl", thermal, stop, ready), daemon=True)
    watch.start()
    try:
        assert ready.wait(10)
        with (out / "process.jsonl").open("x") as f:
            for slot, job in enumerate(plan["jobs"]):
                dest = out / f"{slot:03d}"
                dest.mkdir()
                env = environment(job["engine"], build)
                cmd = [sys.executable, "-B", __file__, "worker", str(dest), stage, json.dumps(job)]
                with (dest / "log.txt").open("x") as log:
                    start = stamp()
                    before = child_cpu()
                    t = clock()
                    rc = subprocess.run(cmd, env=env, stdout=log, stderr=log).returncode
                    wall = clock() - t
                    used = child_cpu() - before
                size = sum(p.stat().st_size for p in dest.iterdir())
                if stage == "F01":
                    size += (out / (job["group"][0] + ".npz")).stat().st_size
                print(
                    json.dumps(
                        dict(
                            slot=slot,
                            start=start,
                            end=stamp(),
                            wall_s=wall,
                            cpu_s=used,
                            size_bytes=size,
                            rc=rc,
                        )
                    ),
                    file=f,
                    flush=True,
                )
                print(slot, job["mode"], job["group"], round(wall, 3), used, rc, flush=True)
                if rc:
                    raise RuntimeError((dest / "log.txt").read_text()[-1500:])
    finally:
        stop.set()
        watch.join()


if __name__ == "__main__":
    if sys.argv[1] == "worker":
        work(Path(sys.argv[2]), sys.argv[3], json.loads(sys.argv[4]))
    else:
        main(sys.argv[1], *[Path(p).resolve() for p in sys.argv[2:6]])
