"""One pilot, frozen allocation, then sixteen independent CPU jobs. No external labels."""

import csv
import hashlib
import os
import subprocess
import sys
from importlib.util import module_from_spec, spec_from_file_location
from itertools import combinations
from pathlib import Path
from time import perf_counter

import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE / "results/study"
ROOT = 2026123116
V11 = HERE.parent / "v11/results/1gcyA02"
spec = spec_from_file_location("v16_md", HERE.parent / "v8/trial.py")
v = module_from_spec(spec)
spec.loader.exec_module(v)
COMBOS = np.asarray(list(combinations(range(4), 2)))
MODES = ("adaptive", "uniform")
INCIDENCE = np.stack([np.isin(np.arange(4), pair) for pair in COMBOS]).astype(float)


def rows(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def table(path, records):
    with path.open("x", newline="") as fp:
        writer = csv.DictWriter(fp, list(records[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(records)


def seed(index, phase, kind):
    return (
        int(np.random.SeedSequence([ROOT, index, phase, kind]).generate_state(1)[0]) % 2147483646
        + 1
    )


def tag(i):
    return f"generate-{i // 4}-{i % 4}"


def starting_points():
    # npz is lazy. Only member candidates.npy is decoded, never paths/ends/thermo.
    batches = []
    for b in range(4):
        with np.load(V11 / f"generate-{b}.npz", allow_pickle=False) as z:
            batches.append(z["candidates"])
    x = np.concatenate(batches)
    assert x.shape == (16, 797, 3) and np.isfinite(x).all()
    return x


def frozen():
    if not __debug__:
        raise ValueError("assertions required")
    assert v.digest(HERE / "PROTOCOL.md") == (HERE / "protocol.sha256").read_text().split()[0]
    seeds = [seed(i, f, k) for i, f, k in np.ndindex(16, 3, 2)] + [
        seed(i, 3, k) for i, k in np.ndindex(4, 2)
    ]
    assert len(set(seeds)) == len(seeds)
    return dict(
        protocol=v.digest(HERE / "PROTOCOL.md"),
        engine=v.source(),
        code=v.digest(HERE / "trial16.py"),
        root=ROOT,
        coordinates=hashlib.sha256(starting_points().tobytes()).hexdigest(),
    )


def utilities(paths, thermal):
    with np.load(v.A) as f:
        ref = f["x0"][f["ca"]]
    x = paths[:, -3:].astype(float)
    i, j = np.triu_indices(56, 4)
    use = np.linalg.norm(ref[i] - ref[j], axis=1) < 0.77
    retention = (np.linalg.norm(x[:, :, i[use]] - x[:, :, j[use]], axis=-1) <= 0.95).mean((1, 2))
    d = np.linalg.norm(x[:, :, v.PAIRS[:, 0]] - x[:, :, v.PAIRS[:, 1]], axis=-1)
    m = d.min(-1).mean(-1)
    q = 1 / (1 + np.exp(-((m - 0.83) / 0.065)))
    temp = thermal[:, -3:, 1].mean(-1)
    uncertain = 4 * q * (1 - q)
    value = q * retention * np.exp(-np.abs(temp - 320.0) / 120.0)
    utility = 1.25 * uncertain + 2 * value
    return dict(
        pilot_min_nm=m,
        pilot_q=q,
        pilot_uncertainty=uncertain,
        pilot_native=retention,
        pilot_temp_K=temp,
        pilot_value=value,
        pilot_utility=utility,
    )


def policy(x, mode, block):
    assert mode in MODES and x.shape == (4,) and np.isfinite(x).all()
    u = x[COMBOS].sum(1)
    f = np.exp(u - u.max())
    probs = 0.25 / 6 + 0.75 * f / f.sum() if mode == "adaptive" else np.full(6, 1 / 6)
    p = probs @ INCIDENCE
    assert np.all(p >= 0.125 - 1e-12) and np.isclose(p.sum(), 2)
    draw_seed = seed(block, 3, MODES.index(mode))
    chosen = int(np.random.default_rng(draw_seed).choice(6, p=probs))
    return probs, p, draw_seed, chosen


def allocate(paths, thermal):
    data = utilities(paths, thermal)
    decisions = []
    combos = []
    for b in range(4):
        records = [
            dict(
                candidate_id=tag(4 * b + j),
                block=b,
                slot=j,
                **{k: r[4 * b + j] for k, r in data.items()},
            )
            for j in range(4)
        ]
        for mode in MODES:
            prob, p, draw, win = policy(data["pilot_utility"][4 * b : 4 * b + 4], mode, b)
            for n, (a, c) in enumerate(COMBOS):
                combos.append(
                    dict(
                        block=b,
                        mode=mode,
                        slot_a=int(a),
                        slot_b=int(c),
                        probability=prob[n],
                        seed=draw,
                        picked=int(n == win),
                    )
                )
            for j in range(4):
                records[j]["p_" + mode] = float(p[j])
                records[j]["pick_" + mode] = int(INCIDENCE[win, j])
        decisions.extend(records)
    return decisions, combos


def job(folder, index):
    begin = perf_counter()
    sys.path.insert(0, str(v.INTERNAL))
    from system_md import app, load_domain, mm

    assert mm.__version__ == "8.6.1"
    assert v.read(folder / "freeze.json") == frozen()
    if index >= 0:
        assert (folder / "allocation.json").is_file() and index < 16
        lock = v.read(folder / "allocation.json")
        for key, h in lock["files"].items():
            assert v.digest(folder / key) == h
    initial = starting_points()
    top, _ = load_domain(v.INTERNAL / "data", "1gcyA02")
    ca = np.load(v.A)["ca"]
    _, raw, _ = v.make_system(mm, app, top, ca)
    assert raw.getNumParticles() == 797
    system = hashlib.sha256(mm.XmlSerializer.serialize(raw).encode()).hexdigest()
    dof = 3 * 797 - raw.getNumConstraints() - 3
    platform = mm.Platform.getPlatformByName("CPU")
    props = {"Threads": "2", "DeterministicForces": "true"}
    name = "pilot" if index < 0 else tag(index)
    tasks = [(i, 0) for i in range(16)] if index < 0 else [(index, 1), (index, 2)]
    n = 4 if index < 0 else 40
    paths = np.empty((len(tasks), n + 1, 56, 3), dtype=np.float32)
    thermo = np.empty((len(tasks), n + 1, 2))
    ends = np.empty((len(tasks), 797, 3), np.float32)
    shots = []
    ready = perf_counter()
    for k, (i, stage) in enumerate(tasks):
        tick = perf_counter()
        it = mm.LangevinMiddleIntegrator(320.0, 1.0, 0.002)
        it.setConstraintTolerance(1e-6)
        it.setRandomNumberSeed(seed(i, stage, 1))
        ctx = mm.Context(raw, it, platform, props)
        ctx.setPositions(initial[i])
        ctx.applyConstraints(1e-6)
        ctx.setVelocitiesToTemperature(320.0, seed(i, stage, 0))
        ctx.applyVelocityConstraints(1e-6)
        for j in range(n + 1):
            if j:
                it.step(50)
            snap = ctx.getState(positions=True, energy=True)
            pos = snap.getPositions(asNumpy=True)._value
            assert np.isfinite(pos).all()
            paths[k, j] = pos[ca]
            thermo[k, j] = [
                snap.getPotentialEnergy()._value,
                2 * snap.getKineticEnergy()._value / (0.00831446261815324 * dof),
            ]
        ends[k] = pos
        del ctx, it
        shots.append(
            dict(
                index=i,
                stage=stage,
                seed=seed(i, stage, 0),
                noise=seed(i, stage, 1),
                steps=n * 50,
                elapsed_s=perf_counter() - tick,
            )
        )
    stop = perf_counter()
    assert np.isfinite(thermo).all()
    file = folder / (name + ".npz")
    with file.open("xb") as f:
        np.savez_compressed(f, paths=paths, thermo=thermo, ends=ends)
    v.save(
        folder / (name + ".json"),
        dict(
            index=index,
            shots=shots,
            setup_s=ready - begin,
            simulation_s=stop - ready,
            digest=v.digest(file),
            archive_s=perf_counter() - stop,
            system=system,
            openmm=mm.__version__,
            cpu=props,
            numpy=np.__version__,
            allocation=v.digest(folder / "allocation.json") if index >= 0 else None,
        ),
    )


def launch(folder):
    start = perf_counter()
    folder.mkdir(exist_ok=False, parents=True)
    v.save(folder / "freeze.json", frozen())
    setup = perf_counter() - start
    env = dict(
        os.environ,
        OPENMM_CPU_THREADS="2",
        OMP_NUM_THREADS="1",
        OPENBLAS_NUM_THREADS="1",
        VECLIB_MAXIMUM_THREADS="1",
        PYTHONDONTWRITEBYTECODE="1",
    )

    def call(i):
        tick = perf_counter()
        subprocess.run([sys.executable, "-B", __file__, str(folder), str(i)], check=True, env=env)
        t = perf_counter() - tick
        print(i, round(t, 3), flush=True)
        return t

    pilot = call(-1)
    before = perf_counter()
    with np.load(folder / "pilot.npz") as z:
        decisions, combos = allocate(z["paths"], z["thermo"])
    table(folder / "design.csv", decisions)
    table(folder / "pairs.csv", combos)
    order = np.random.default_rng(ROOT + 1).permutation(16).tolist()
    digests = {
        k: v.digest(folder / k)
        for k in ("freeze.json", "pilot.npz", "pilot.json", "design.csv", "pairs.csv")
    }
    v.save(folder / "allocation.json", dict(files=digests, order=order))
    dispatch = perf_counter() - before
    ledger = []
    for i in order:
        cost = call(i)
        ledger.append(dict(index=i, cold_s=cost, receipt=v.digest(folder / (tag(i) + ".json"))))
    v.save(
        folder / "completed.json",
        dict(
            ledger=ledger,
            pilot_s=pilot,
            dispatch_s=dispatch,
            setup_s=setup,
            allocation=v.digest(folder / "allocation.json"),
            elapsed_s=perf_counter() - start,
        ),
    )


if __name__ == "__main__":
    if len(sys.argv) == 3:
        job(Path(sys.argv[1]), int(sys.argv[2]))
    else:
        launch(OUT if len(sys.argv) == 1 else Path(sys.argv[1]))
