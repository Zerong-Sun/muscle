"""V5: prepare each constrained starting state once, then run independent cold arms."""

import hashlib
import os
import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory
from time import perf_counter

import numpy as np

HERE = Path(__file__).resolve().parent
V2 = HERE.parent / "v2"
OUT = HERE / "results/Villin-005"
ROOT = 2026123059
sys.path[:0] = [str(V2), str(HERE.parents[4])]
from design import BASE, ORDER, RAW, digest, dump, read, rows, table, validate  # noqa: E402
from design import velocity_seed as v2_seed  # noqa: E402


def velocity_seed(block, draw):
    return int(np.random.SeedSequence([ROOT, 1, block, draw]).generate_state(1)[0])


def select(progress, block, water):
    if progress.shape != (4, 4) or not np.isfinite(progress).all():
        raise ValueError("invalid progress")
    rank = np.argsort(-progress[:, -1], kind="stable")
    rng = np.random.default_rng([ROOT, 2, block, water])
    w = np.zeros(4, int)
    w[rank[np.array([0, 2]) + rng.integers(2, size=2)]] = 2
    return w


def sources():
    validate()
    assert digest(HERE / "PROTOCOL.md") == (HERE / "protocol.sha256").read_text().split()[0]
    seeds = {velocity_seed(b, d) for b in range(24, 72) for d in range(4)}
    old = {v2_seed(b, d) for b in range(24, 72) for d in range(4)}
    old.update(int(r["seed"]) for r in rows(RAW / "runs.csv"))
    assert len(seeds) == 192 and not old.intersection(seeds)
    files = [
        HERE / "PROTOCOL.md",
        HERE / "experiment.py",
        V2 / "score.py",
        V2 / "design.py",
        V2 / "worker.py",
    ]
    files.extend(BASE / "physical" / k for k in ("physics.py", "common.py", "design.json"))
    return {str(p.relative_to(HERE.parents[1])): digest(p) for p in files}


def work(dest, scratch, arm, half):
    t = perf_counter()
    import openmm
    from worker import common, frames, phase, physics

    sources()
    gpu = physics.Context(physics.templates()[0])
    m = read(RAW / "models.json")["systems"]["explicit"]
    assert gpu.system_hash == m["system_hash"] and gpu.info == m["properties"]
    with np.load(RAW / "start.npz") as z:
        base = z["explicit"].astype(float)
        ref = base[gpu.ca]
        np.testing.assert_array_equal(z["mass"], gpu.mass)

    def position_hash():
        assert gpu.ctx.getStepCount() == 0
        x = gpu.ctx.getState(positions=True).getPositions(asNumpy=True).value_in_unit(physics.POS)
        return common.fingerprint(x)

    if arm == "prepare":
        with np.load(RAW / "baths.npz") as z:
            baths = [z["water0"], z["water1"]]
        states = []
        for b, w, j in np.ndindex(48, 2, 4):
            xyz = base.copy()
            xyz[584:] = baths[w][b]
            b += 24
            seed = velocity_seed(b, j)
            gpu.start(xyz, physics.maxwell(gpu.mass, seed))
            e, h = phase(gpu)
            path = scratch / f"{b}-{w}-{j}"
            path.write_bytes(gpu.ctx.createCheckpoint())
            states.append(
                dict(
                    block=b,
                    water=w,
                    draw=j,
                    seed=seed,
                    state=digest(path),
                    v_hash=h,
                    pos=position_hash(),
                    energy=e,
                )
            )
        table(dest / "initial.csv", states)
        dump(
            dest / "environment.json",
            dict(
                openmm=openmm.__version__,
                numpy=np.__version__,
                system=gpu.system_hash,
                hardware=gpu.info,
                initial=digest(dest / "initial.csv"),
            ),
        )
        return
    assert arm in ("screen", "direct") and half in (0, 1)
    folder = dest / f"{arm}-{half}"
    folder.mkdir()
    trajectory = np.full((24, 2, 4, 10, 35, 3), np.nan, np.float32)
    entries = []
    costs = []
    ready = perf_counter()
    for i in range(24):
        b = 24 + i + half * 24
        for w in (b % 2, 1 - b % 2):
            group = trajectory[i, w]
            checkpoints = []
            records = []
            timer = dict(prefix_s=0.0, select_s=0.0, checkpoint_s=0.0, suffix_s=0.0)
            for j in range(4):
                start = perf_counter()
                raw = (scratch / f"{b}-{w}-{j}").read_bytes()
                gpu.ctx.loadCheckpoint(raw)
                e, h = phase(gpu)
                records.append(
                    dict(
                        block=b,
                        water=w,
                        draw=j,
                        seed=velocity_seed(b, j),
                        state=hashlib.sha256(raw).hexdigest(),
                        v_hash=h,
                        pos=position_hash(),
                        e0=e,
                        e1=None,
                    )
                )
                group[j, :4] = frames(gpu, 4)
                timer["prefix_s"] += perf_counter() - start
                start = perf_counter()
                if arm == "direct":
                    group[j, 4:] = frames(gpu, 6)
                    records[j]["e1"] = phase(gpu)[0]
                    timer["suffix_s"] += perf_counter() - start
                else:
                    checkpoints.append(gpu.ctx.createCheckpoint())
                    timer["checkpoint_s"] += perf_counter() - start
            start = perf_counter()
            weight = (
                select(common.aligned_rmsd(group[:, :4], ref), b, w)
                if arm == "screen"
                else np.ones(4, int)
            )
            timer["select_s"] += perf_counter() - start
            for j in range(4):
                if arm == "screen" and weight[j]:
                    start = perf_counter()
                    gpu.ctx.loadCheckpoint(checkpoints[j])
                    assert gpu.ctx.getStepCount() == 40
                    timer["checkpoint_s"] += perf_counter() - start
                    start = perf_counter()
                    group[j, 4:] = frames(gpu, 6)
                    records[j]["e1"] = phase(gpu)[0]
                    timer["suffix_s"] += perf_counter() - start
                entries.append(
                    dict(**records[j], weight=int(weight[j]), steps=100 if weight[j] else 40)
                )
            costs.append(dict(block=b, water=w, **timer))
    end = perf_counter()
    table(folder / "runs.csv", entries)
    table(folder / "costs.csv", costs)
    np.savez_compressed(folder / "frames.npz", ca=trajectory)
    dump(
        folder / "receipt.json",
        dict(
            method=arm,
            half=half,
            system=gpu.system_hash,
            hardware=gpu.info,
            setup_s=ready - t,
            simulation_s=end - ready,
            save_s=perf_counter() - end,
            files={p.name: digest(p) for p in folder.iterdir()},
        ),
    )


def launch(dest):
    start = perf_counter()
    assert __debug__
    dest.mkdir(parents=True, exist_ok=False)
    dump(dest / "freeze.json", dict(source=sources(), order=ORDER, root=ROOT, python=sys.version))
    ledger = []
    env = dict(
        os.environ,
        OMP_NUM_THREADS="1",
        OPENBLAS_NUM_THREADS="1",
        VECLIB_MAXIMUM_THREADS="1",
        OPENMM_CPU_THREADS="1",
        PYTHONDONTWRITEBYTECODE="1",
    )
    with TemporaryDirectory(dir=dest) as folder:
        for arm, half in (("prepare", -1), *ORDER):
            t = perf_counter()
            subprocess.run(
                [sys.executable, "-B", __file__, "worker", str(dest), folder, arm, str(half)],
                check=True,
                env=env,
            )
            duration = perf_counter() - t
            print(arm, half, duration, flush=True)
            if arm == "prepare":
                prep = duration
            else:
                ledger.append(
                    dict(
                        method=arm,
                        half=half,
                        wall_s=duration,
                        receipt=digest(dest / f"{arm}-{half}/receipt.json"),
                    )
                )
    table(dest / "wall.csv", ledger)
    checks = {name: digest(dest / name) for name in ("environment.json", "freeze.json", "wall.csv")}
    dump(
        dest / "completed.json",
        dict(files=checks, initial_s=prep, elapsed_s=perf_counter() - start),
    )


if __name__ == "__main__":
    if len(sys.argv) == 6 and sys.argv[1] == "worker":
        work(Path(sys.argv[2]), Path(sys.argv[3]), sys.argv[4], int(sys.argv[5]))
    else:
        launch(Path(sys.argv[1]) if len(sys.argv) > 1 else OUT)
