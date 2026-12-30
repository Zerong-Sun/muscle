"""Independent, unrestrained all-atom launches at every bridge knot."""

import os
import sys
from pathlib import Path
from time import perf_counter

import common as c
import numpy as np
import openmm as mm
from openmm import unit

sys.path.insert(0, str(c.D / "internal"))
import system_md  # noqa: E402


def launch(x, i, j, k):
    t = perf_counter()
    seed = c.SEED + 1000 * i + 100 * j + 2 * k
    row = dict(
        path=i, node=j, repeat=k, thermostat_seed=seed, velocity_seed=seed + 1, weight=1 / 16
    )
    xyz = np.full((6, 799, 3), np.nan, dtype="f4")
    energy = np.full(6, np.nan)
    try:
        _, ctx, it, props = system_md.create(c.DATA, c.CODE, seed, warm=x.astype(float))
        row["device"] = props
        row["setup_s"] = perf_counter() - t
        t1 = perf_counter()
        ctx.applyConstraints(1.0e-6)
        mm.LocalEnergyMinimizer.minimize(ctx, 50.0, 150)
        ctx.applyConstraints(1.0e-6)
        ctx.setVelocitiesToTemperature(320 * unit.kelvin, seed + 1)
        row["min_s"] = perf_counter() - t1
        t2 = perf_counter()
        for frame, steps in enumerate((0, 100, 125, 125, 125, 125)):
            if steps:
                it.step(steps)
            state = ctx.getState(positions=True, energy=True)
            xyz[frame] = state.getPositions(asNumpy=True).value_in_unit(unit.nanometer)
            energy[frame] = state.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
            if not np.isfinite(xyz[frame]).all() or not np.isfinite(energy[frame]):
                raise ArithmeticError("nonfinite state")
        row["md_s"] = perf_counter() - t2
        row["error"] = ""
    except Exception as exc:
        row["error"] = repr(exc)
        print(row["error"], flush=True)
    row["compute_s"] = perf_counter() - t
    return xyz, energy, row


def run(out):
    assert c.digest(out / "bridges.npz") == c.read(out / "proposal.json")["archive"]
    paths = np.load(out / "bridges.npz")["raw"]
    ledger = []
    for i, path in enumerate(paths):
        coords = np.empty((5, 2, 6, 799, 3), dtype="f4")
        en = np.empty((5, 2, 6))
        rows = []
        for j in np.roll(np.arange(5), i % 5):
            for k in range(2):
                x, e, row = launch(path[j], i, int(j), k)
                rows.append(row)
                coords[j, k] = x
                en[j, k] = e
        t = perf_counter()
        p = out / f"path{i}.npz"
        with p.open("xb") as handle:
            np.savez_compressed(handle, xyz=coords, energy=en)
        with np.load(p) as f:
            np.testing.assert_array_equal(coords, f["xyz"])
            np.testing.assert_array_equal(en, f["energy"])
        digest = c.digest(p)
        ledger.append(dict(path=i, rows=rows, sha=digest, archive_s=perf_counter() - t))
        print(
            i,
            round(sum(r["compute_s"] for r in rows), 3),
            sum(bool(r["error"]) for r in rows),
            flush=True,
        )
        if i == 0 and all(r["error"] for r in rows):
            raise RuntimeError("no valid MD")
    c.dump(out / "md.json", dict(openmm=mm.__version__, numpy=np.__version__, ledger=ledger))


if __name__ == "__main__":
    run(Path(os.environ["OUT"]))
