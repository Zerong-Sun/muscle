"""GPU worker. The original C5 OpenCL context, PME grid, time step and atom order are fixed."""

import sys
from pathlib import Path
from time import perf_counter

import numpy as np
from openmm import unit
from design import RAW, digest, dump, read, select, table, validate, velocity_seed
from molecular_dynamics.database.frontier.c5.v1.physical import common, physics


def frames(gpu, n):
    ca = []
    for _ in range(n):
        gpu.integrator.step(10)
        ca.append(
            gpu.ctx.getState(positions=True)
            .getPositions(asNumpy=True)
            .value_in_unit(physics.POS)[gpu.ca]
        )
    return np.asarray(ca, dtype=np.float32)


def phase(gpu):
    s = gpu.ctx.getState(energy=True, velocities=True)
    e = (s.getPotentialEnergy() + s.getKineticEnergy()).value_in_unit(unit.kilojoule_per_mole)
    v = s.getVelocities(asNumpy=True).value_in_unit(physics.VEL)
    if not np.isfinite(e) or not np.isfinite(v).all():
        raise ValueError("nonfinite state")
    return float(e), common.fingerprint(v)


def sample(path, method, half):
    if method not in ("screen", "direct") or half not in (0, 1):
        raise ValueError("unknown task")
    t = perf_counter()
    path.mkdir(parents=True, exist_ok=False)
    validate()
    system, _, _, _ = physics.templates()
    gpu = physics.Context(system)
    meta = read(RAW / "models.json")["systems"]["explicit"]
    if gpu.system_hash != meta["system_hash"] or gpu.info != meta["properties"]:
        raise ValueError(f"unexpected GPU or force field {gpu.info} {gpu.system_hash}")
    with np.load(RAW / "start.npz", allow_pickle=False) as z:
        base = z["explicit"].astype(float)
        np.testing.assert_array_equal(z["mass"], gpu.mass)
    with np.load(RAW / "baths.npz", allow_pickle=False) as z:
        baths = [z[f"water{i}"] for i in range(2)]
    ref = base[gpu.ca]
    trajectory = np.full((24, 2, 4, 10, 35, 3), np.nan, dtype=np.float32)
    entries, ledger = [], []
    prepared = perf_counter()
    for pair in range(24):
        index = half * 24 + pair
        b = 24 + index
        for w in (b % 2, 1 - b % 2):
            xyz = base.copy()
            xyz[584:] = baths[w][index]
            group = trajectory[pair, w]
            costs = dict(prefix_s=0.0, select_s=0.0, checkpoint_s=0.0, suffix_s=0.0)
            marks = []
            checkpoints = []
            screen = method == "screen"
            for j in range(4):
                start = perf_counter()
                seed = velocity_seed(b, j)
                gpu.start(xyz, physics.maxwell(gpu.mass, seed))
                e0, h = phase(gpu)
                group[j, :4] = frames(gpu, 4)
                costs["prefix_s"] += perf_counter() - start
                mid = perf_counter()
                record = dict(block=b, water=w, draw=j, seed=seed, v_hash=h, e0=e0, e1=None)
                if screen:
                    checkpoints.append(gpu.ctx.createCheckpoint())
                    costs["checkpoint_s"] += perf_counter() - mid
                else:
                    group[j, 4:] = frames(gpu, 6)
                    record["e1"] = phase(gpu)[0]
                    costs["suffix_s"] += perf_counter() - mid
                marks.append(record)
            start = perf_counter()
            weights = (
                select(common.aligned_rmsd(group[:, :4], ref), b, w) if screen else np.ones(4, int)
            )
            costs["select_s"] = perf_counter() - start
            for j in range(4):
                if screen and weights[j]:
                    start = perf_counter()
                    gpu.ctx.loadCheckpoint(checkpoints[j])
                    if gpu.ctx.getStepCount() != 40:
                        raise ValueError("time changed")
                    costs["checkpoint_s"] += perf_counter() - start
                    start = perf_counter()
                    group[j, 4:] = frames(gpu, 6)
                    marks[j]["e1"] = phase(gpu)[0]
                    costs["suffix_s"] += perf_counter() - start
                marks[j]["weight"] = int(weights[j])
                marks[j]["steps"] = 100 if weights[j] else 40
                entries.append(marks[j])
            ledger.append(dict(block=b, water=w, **costs))
        print(method, b, round(perf_counter() - t, 3), flush=True)
    end = perf_counter()
    table(path / "runs.csv", entries)
    table(path / "costs.csv", ledger)
    np.savez_compressed(path / "frames.npz", ca=trajectory)
    dump(
        path / "receipt.json",
        dict(
            method=method,
            half=half,
            hardware=gpu.info,
            system=gpu.system_hash,
            setup_s=prepared - t,
            simulation_s=end - prepared,
            save_s=perf_counter() - end,
            files={p.name: digest(p) for p in path.iterdir()},
        ),
    )


if __name__ == "__main__":
    sample(Path(sys.argv[1]), sys.argv[2], int(sys.argv[3]))
