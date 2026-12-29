"""N02 integrated OpenMM benchmark. One child process per paired observation."""
import ctypes
from hashlib import sha256
import json
import os
from pathlib import Path
import platform
import subprocess
import sys
from threading import Thread, Event
from time import perf_counter as clock

HERE = Path(__file__).resolve().parent
V1 = HERE.parents[1] / "v1"
sys.path.insert(0, str(V1))
from campaign import observe, stamp

ARMS = ("base", "class", "speed")
SEEDS = (202, 303, 404)
CASES = ("water", "villin")
SETTINGS = dict(
    WG="128", NARROW="1", EW="fp7", SKIN="0.14", CENTER="1", MOTION="1", LOCAL_RANK="1",
    MD_TORQUE="1", MD_REG="1", MD_JOIN="1", MD_BOND="1", MD_CARRY="1", MD_CM="100",
    MD_SYNC="1", MD_POLISH_TIGHT="1", V13_ORDER="split", V13_BOUNDS="normal",
    V14_ORDER="5", V14_FAST="1", V14_PERIOD="32", V16_LAYOUT="2,7,8,9,0,256", V17_VIEW="0,64",
)


def jobs():
    for kind, n, seeds in (("audit", 100, [202]), ("timed", 500, SEEDS)):
        for r, seed in enumerate(seeds):
            for case in CASES[::(-1 if r % 2 else 1)]:
                order = ARMS[r:] + ARMS[:r]
                if case == "water":
                    order = order[::-1]
                for pos, arm in enumerate(order, 1):
                    yield dict(kind=kind, steps=n, case=case, seed=seed, arm=arm, pos=pos)


def environment(build, arm, diag):
    env = {k:v for k,v in os.environ.items() if k in
           ("HOME", "PATH", "TMPDIR", "LANG", "GMX_INC", "USER", "LOGNAME")}
    env.update(SETTINGS, E1_NB=arm, VECLIB_MAXIMUM_THREADS="1", OMP_NUM_THREADS="1",
               OPENBLAS_NUM_THREADS="1", PYTHONDONTWRITEBYTECODE="1",
               OPENMM_PLUGIN_DIR=str(build/("n02probe" if diag else "n02")))
    if diag:
        env.update(N02_AUDIT="1", FLAGS="1", TILES="1")
    return env


def worker(dest, case, seed, steps):
    import numpy as np
    from prepare import mm, topology, GRIDS

    t = clock()
    system, _, nb = topology(case)
    system_sha = sha256(mm.XmlSerializer.serialize(system).encode()).hexdigest()
    p = mm.Platform.getPlatformByName("OpenCL")
    plugin = Path(os.environ["OPENMM_PLUGIN_DIR"])/"libOpenMMOpenCL.dylib"
    assert plugin.resolve() in [Path(x).resolve() for x in mm.pluginLoadedLibNames]
    assert mm.__version__ == "8.6.1"
    it = mm.VerletIntegrator(.002)
    it.setConstraintTolerance(1e-6)
    ctx = mm.Context(system, it, p, dict(Precision="single", DeviceIndex="0", UseCpuPme="false"))
    props = {k:p.getPropertyValue(ctx, k) for k in p.getPropertyNames()}
    assert props["DeviceName"] == "Apple M2 Pro" and props["Precision"] == "single"
    assert props["UseCpuPme"] == "false" and tuple(nb.getPMEParametersInContext(ctx)[1:]) == GRIDS[case]
    with np.load(dest.parent/"in"/f"{case}_{seed}.npz") as raw:
        x, v = raw["x"], raw["v"]
    ctx.setPositions(x.astype(float))
    ctx.setVelocities(v.astype(float))
    i,j,r = zip(*(system.getConstraintParameters(k) for k in range(system.getNumConstraints())))
    i, j, r = np.array(i), np.array(j), np.array([u._value for u in r])
    setup = clock()-t
    coords, velocities, forces, rows = [], [], [], []
    for step in range(0, steps+1, 100):
        t = clock()
        if step:
            it.step(100)
        call = clock()-t
        t = clock()
        st = ctx.getState(positions=True, velocities=True, forces=True, energy=True)
        xx, vv, ff = [g(asNumpy=True)._value for g in (st.getPositions, st.getVelocities, st.getForces)]
        u, k = st.getPotentialEnergy()._value, st.getKineticEnergy()._value
        read = clock()-t
        err = float(np.abs(np.linalg.norm(xx[i]-xx[j],axis=1)-r).max())
        assert st.getStepCount() == step and err < 1e-5
        assert np.isfinite(u+k) and all(np.isfinite(a).all() for a in (xx,vv,ff))
        coords.append(xx)
        velocities.append(vv)
        forces.append(ff)
        rows.append(dict(step=step, potential=u, kinetic=k, max_constraint_nm=err,
                         step_call_s=call, sync_read_s=read))
    t = clock()
    hashes = {}
    for key, array in (("x", coords), ("v", velocities), ("f", forces)):
        a = np.asarray(array, dtype="<f8")
        if np.array_equal(a, a.astype("<f4")):
            a = a.astype("<f4")
        with (dest/(key+".npy")).open("xb") as file:
            np.save(file, a)
            file.flush()
            os.fsync(file.fileno())
        hashes[key] = sha256(a.tobytes()).hexdigest()
    write = clock()-t
    meta = dict(system=system_sha, openmm=mm.__version__, revision=mm.version.git_revision,
                platform=props, hashes=hashes, n=len(x), setup_s=setup, write_s=write, samples=rows)
    (dest/"meta.json").write_text(json.dumps(meta, allow_nan=False, indent=2)+"\n")
    del ctx, it


def main(build, out):
    if not __debug__:
        raise RuntimeError("Do not use -O")
    out.mkdir()
    src = build.parent/"in"
    (out/"in").mkdir()
    for p in src.iterdir():
        if p.suffix in (".npz", ".json"):
            (out/"in"/p.name).write_bytes(p.read_bytes())
    for r in json.loads((out/"in/inputs.json").read_text()):
        assert sha256((out/"in"/r["file"]).read_bytes()).hexdigest() == r["sha256"]
    generated = {}
    for line in (build/"n02.sha256").read_text().splitlines():
        h, name = line.split()
        assert sha256((build/name).read_bytes()).hexdigest() == h
        generated[name] = h
    files = [HERE/f for f in ("patch.py", "run.py", "prepare.py", "build.sh")]
    files += [V1/f for f in ("campaign.py", "thermal.m", "neighbor/audit.py", "build/build.sh")]
    files.append(HERE.parents[4]/"gpu/src/check_list.inc")
    base = (ctypes.c_uint32*2)()
    assert ctypes.CDLL(None).mach_timebase_info(ctypes.byref(base)) == 0
    plan = dict(start=stamp(), timebase=list(base), generated=generated, settings=SETTINGS,
                python=platform.python_version(), platform=platform.platform(), jobs=list(jobs()),
                sources={str(f.relative_to(HERE.parents[4])):sha256(f.read_bytes()).hexdigest()
                         for f in files})
    (out/"plan.json").write_text(json.dumps(plan, indent=2)+"\n")
    stop, ready = Event(), Event()
    watch = Thread(target=observe, args=(out/"load.jsonl", build/"n02thermal", stop, ready), daemon=True)
    watch.start()
    try:
        assert ready.wait(10)
        with (out/"process.jsonl").open("x") as ledger:
            for slot, job in enumerate(plan["jobs"]):
                dest = out/f"{slot:03d}"
                dest.mkdir()
                cmd = [sys.executable, "-B", str(HERE/"run.py"), "worker", str(dest), job["case"],
                       str(job["seed"]), str(job["steps"])]
                env = environment(build, job["arm"], job["kind"] == "audit")
                with (dest/"log.txt").open("x") as log:
                    start = stamp()
                    t = clock()
                    p = subprocess.run(cmd, env=env, cwd=dest, stdout=log, stderr=log)
                    wall = clock()-t
                print(json.dumps(dict(slot=slot, start=start, end=stamp(), wall_s=wall,
                                      rc=p.returncode)), file=ledger, flush=True)
                print(slot, job, round(wall, 3), flush=True)
                text = (dest/"log.txt").read_text()
                if p.returncode != 0:
                    raise RuntimeError(text[-2400:])
                assert "N02,"+job["arm"]+"," in text and "V17 " in text
                if job["kind"] == "audit":
                    records = [r for r in text.splitlines() if r.startswith("LIST,")]
                    assert len(records) == 6 and all(r.endswith(",0,0,0") for r in records), records
                    assert "K,computeNonbonded," in text
    finally:
        stop.set()
        watch.join()


if __name__ == "__main__":
    if sys.argv[1] == "worker":
        worker(Path(sys.argv[2]), sys.argv[3], int(sys.argv[4]), int(sys.argv[5]))
    else:
        main(*[Path(p).resolve() for p in sys.argv[1:]])
