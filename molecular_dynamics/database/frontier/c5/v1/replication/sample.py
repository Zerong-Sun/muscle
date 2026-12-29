"""Independent water microstates, fixed baseline and radius, no outcome selection."""

import argparse
import platform
import time
from datetime import datetime
from pathlib import Path

import numpy as np
import openmm as mm

from ..physical.common import (
    CFG,
    END,
    HERE,
    PROTEIN,
    WATER,
    digest,
    dump,
    fingerprint,
    output_digest,
    read,
    seed,
    table,
)
from ..physical.physics import maxwell
from ..physical.score import RAW, B, N, check_inputs, rows
from ..physical.simulate import build, timed


def main(out):
    start, cpu = time.perf_counter(), time.process_time()
    check_inputs(RAW)
    out.mkdir(parents=True, exist_ok=False)
    files = [
        "simulate.py",
        "common.py",
        "physics.py",
        "statistics_c5.py",
        "design.json",
        "../replication/sample.py",
        "../replication/PROTOCOL.md",
    ]
    code = output_digest(HERE, files)
    blocks = range(B, 3 * B)
    old = {int(r["seed"]) for r in rows(RAW / "costs.csv")}
    new = [
        seed(stage, b, j)
        for b in blocks
        for stage, count in ((1, 2), (10, N))
        for j in range(count)
    ]
    if len(set(new)) != len(new) or old.intersection(new):
        raise ValueError("seed collision")
    dump(
        out / "freeze.json",
        dict(
            started=datetime.now().astimezone().isoformat(),
            code=code,
            first_seal=digest(RAW / "sealed.json"),
            radius_nm=read(RAW / "freeze.json")["radius_nm"],
            protocol=CFG,
            blocks=list(blocks),
            python=platform.python_version(),
            numpy=np.__version__,
            openmm=mm.__version__,
            system=platform.platform(),
        ),
    )
    contexts, initial, _ = build(out)
    if read(out / "models.json") != read(RAW / "models.json"):
        raise ValueError("model or device changed")
    with np.load(RAW / "start.npz") as z:
        np.testing.assert_array_equal(initial, z["explicit"])
    gpu = contexts["explicit"]
    arms = ("water0", "water1")
    baths = {key: [] for key in arms}
    events, frames, env = [], [], []
    for b in blocks:
        prepared = {}
        for i, key in enumerate(arms):
            rs = seed(1, b, i)
            with timed(out, "prepare", key, b, -1, rs, CFG["water_prep_steps"]):
                pos, en = contexts["water"].prepare(initial, "water", rs)
                np.testing.assert_array_equal(pos[:WATER], initial[:WATER])
                prepared[key] = pos
                baths[key].append(pos[WATER:].astype(np.float32))
                env.append(
                    dict(
                        block=b,
                        arm=key,
                        seed=rs,
                        potential_kj_mol=en,
                        hash=fingerprint(baths[key][-1]),
                    )
                )
        for j in range(N):
            rs = seed(10, b, j)
            schedule = list(arms if (b + j) % 2 == 0 else arms[::-1])
            if j == 0:
                schedule.append("repeat")
            velocity_ref = None
            for arm in schedule:
                with timed(out, "shoot", arm, b, j, rs, END):
                    pos = prepared["water0" if arm == "repeat" else arm]
                    x, v, xyz, en = gpu.shoot(pos, maxwell(gpu.mass, rs))
                    if velocity_ref is None:
                        velocity_ref = v
                    np.testing.assert_array_equal(x, initial[:PROTEIN])
                    np.testing.assert_array_equal(v, velocity_ref)
                    events.append(
                        dict(
                            id=len(frames),
                            arm=arm,
                            block=b,
                            draw=j,
                            seed=rs,
                            x_hash=fingerprint(x),
                            v_hash=fingerprint(v),
                            u0=en[0],
                            k0=en[1],
                            u1=en[2],
                            k1=en[3],
                        )
                    )
                    frames.append(xyz.astype(np.float32))
        print(b, len(events), round(time.perf_counter() - start, 2), flush=True)
    with timed(out, "save", "all"):
        if output_digest(HERE, files) != code:
            raise ValueError("source changed")
        table(out / "runs.csv", events)
        table(out / "environments.csv", env)
        np.savez_compressed(out / "frames.npz", ca=np.asarray(frames))
        np.savez_compressed(out / "baths.npz", **baths)
    dump(
        out / "sealed.json",
        dict(
            finished=datetime.now().astimezone().isoformat(),
            wall_s=time.perf_counter() - start,
            cpu_s=time.process_time() - cpu,
            gpu_count=1,
            concurrent_load="uncontrolled",
            fee=None,
            sha256=output_digest(out, sorted(f.name for f in out.iterdir())),
        ),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    main(parser.parse_args().out.resolve())
