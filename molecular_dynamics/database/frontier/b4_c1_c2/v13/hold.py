"""Longer independent launches from pre-minimization-tested V6 and V10 structures."""

import argparse
import hashlib
import os
import subprocess
import sys
from pathlib import Path
from time import perf_counter

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "v6"))
import run as r  # noqa: E402

OUT = HERE / "results/2026-12-30/hold"
PREVIOUS = HERE.parent / "v10/results/2026-12-30"
ARMS = ["direct", "open", "conditional"]
ORDER = [(a, b) for b in range(3) for a in ARMS[b:] + ARMS[:b]]


def source(arm):
    if arm == "direct":
        return r.OUT, "direct-00.npz"
    return PREVIOUS / arm, "jump-02.npz"


def verify(arm):
    base, name = source(arm)
    wall = r.read(base / "wall.json")
    for p in ("initial.npz", name, "direct.json" if arm == "direct" else "jump.json"):
        assert wall["files"][p] == r.digest(base / p)
    if arm != "direct":
        rows = r.read(base / "jump.json")["rows"]
        idx = 2 if arm == "open" else 3
        assert rows[2]["node"] == 16 and rows[2]["path"] == idx and rows[2]["file"] == name
    return wall["files"][name]


def produce(dest):
    import numpy as np
    import openmm as mm
    from openmm import unit

    t = perf_counter()
    initial = {}
    hashes = {}
    for arm in ARMS:
        base, name = source(arm)
        hashes[arm] = verify(arm)
        with np.load(base / name) as d:
            initial[arm] = d["initial"]
    with np.load(r.OUT / "initial.npz") as d:
        xml = d["xml"].tobytes()
        ca = d["ca"]
    assert hashlib.sha256(xml).hexdigest() == r.read(r.OUT / "setup.json")["system"]
    system = mm.XmlSerializer.deserialize(xml.decode())
    gpu = mm.Platform.getPlatformByName("OpenCL")
    rows = []
    prep = perf_counter() - t
    for idx, (a, b) in enumerate(ORDER):
        launch = perf_counter()
        integ = mm.LangevinMiddleIntegrator(300.0, 1.0, 0.002)
        integ.setConstraintTolerance(1e-6)
        integ.setRandomNumberSeed(610001 + idx)
        ctx = mm.Context(system, integ, gpu, {"DeviceIndex": "0", "Precision": "single"})
        ctx.setPositions(initial[a] * unit.nanometer)
        ctx.setVelocitiesToTemperature(300.0, 510001 + idx)
        ctx.applyVelocityConstraints(1e-6)
        frames = []
        energies = []
        for i in range(50):
            integ.step(50)
            state = ctx.getState(positions=True, energy=True)
            x = state.getPositions(asNumpy=True).value_in_unit(unit.nanometer)
            energy = state.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
            assert np.isfinite(x).all() and np.isfinite(energy)
            frames.append(x[ca])
            energies.append(energy)
        path = dest / f"{a}-{b}.npz"
        with path.open("xb") as f:
            np.savez_compressed(f, frames=frames, energy=energies, last=x)
        props = {k: gpu.getPropertyValue(ctx, k) for k in gpu.getPropertyNames()}
        del ctx, integ
        rows.append(
            dict(
                arm=a,
                rep=b,
                velocity=510001 + idx,
                bath=610001 + idx,
                file=path.name,
                sha=r.digest(path),
                seconds=perf_counter() - launch,
            )
        )
        print(a, b, round(rows[-1]["seconds"], 2), flush=True)
    r.dump(
        dest / "ledger.json",
        dict(sources=hashes, platform=props, rows=rows, prepare_s=prep, openmm=mm.__version__),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", type=Path, default=OUT)
    parser.add_argument("--worker", action="store_true")
    args = parser.parse_args()
    if args.worker:
        produce(args.out)
    else:
        assert __debug__ and not os.getenv("OPENMM_PLUGIN_DIR")
        args.out.mkdir(parents=True)
        assert r.digest(HERE / "PROTOCOL.md") == (HERE / "protocol.sha256").read_text().split()[0]
        t = perf_counter()
        subprocess.run(
            [sys.executable, "-B", str(HERE / "hold.py"), "--worker", "--out", str(args.out)],
            check=True,
        )
        r.dump(
            args.out / "wall.json",
            dict(
                cold=perf_counter() - t,
                ledger=r.digest(args.out / "ledger.json"),
                code=r.digest(HERE / "hold.py"),
                protocol=r.digest(HERE / "PROTOCOL.md"),
            ),
        )
