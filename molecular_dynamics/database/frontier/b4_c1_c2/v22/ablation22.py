"""Post hoc control with exactly the H-involving loss terms disabled."""

import hashlib
import subprocess
import sys
from pathlib import Path
from time import perf_counter

HERE = Path(__file__).resolve().parent


def sha(file):
    return hashlib.sha256(file.read_bytes()).hexdigest()


def energy(dest):
    sys.path.insert(0, str(HERE.parent / "v18"))
    import numpy as np
    import physical18 as md
    from openmm import unit

    ref, _, _, raw = md.prep()
    names = []
    for k, f in enumerate(raw.getForces()):
        names.append(type(f).__name__)
        f.setForceGroup(k)
    ctx = md.mm.Context(raw, md.mm.VerletIntegrator(0.002), md.PLAT, dict(md.PROPS, Threads="1"))
    with np.load(dest / "locked_paths.npz") as z:
        paths = z["paths"]
    components = np.empty((16, 5, len(names)))
    potential = np.empty((16, 5))
    peak = np.empty_like(potential)
    force_rms = np.empty_like(potential)
    atom = np.empty(potential.shape, int)
    E = unit.kilojoule_per_mole
    for i, j in np.ndindex(16, 5):
        if j == 0:
            np.testing.assert_allclose(paths[i, j], ref, atol=1.0e-12, rtol=0)
        ctx.setPositions(paths[i, j])
        s = ctx.getState(energy=True, forces=True)
        potential[i, j] = s.getPotentialEnergy().value_in_unit(E)
        f = s.getForces(asNumpy=True).value_in_unit(E / unit.nanometer)
        mag = np.linalg.norm(f, axis=1)
        peak[i, j] = mag.max()
        force_rms[i, j] = np.sqrt(np.mean(mag**2))
        atom[i, j] = mag.argmax()
        components[i, j] = [
            ctx.getState(energy=True, groups={k}).getPotentialEnergy().value_in_unit(E)
            for k in range(len(names))
        ]
    np.testing.assert_allclose(potential, components.sum(-1), rtol=1e-9, atol=2e-5)
    with (dest / "physical.npz").open("xb") as f:
        np.savez_compressed(
            f,
            names=names,
            components=components,
            potential=potential,
            max_force=peak,
            rms_force=force_rms,
            atom=atom,
        )


def run(root, python):
    t = perf_counter()
    import generate22 as g

    for line in (HERE / "ablation.sha256").read_text().splitlines():
        checksum, name = line.split()
        assert sha(HERE / name) == checksum
    prior = g.read(root / "pool.json")
    assert prior["sha256"] == sha(root / "pool.npz")
    out = root / "ablation"
    out.mkdir(exist_ok=False)
    chain = g.alg.Joint()
    chain.cut[~chain.base.heavy, :] = 0.0
    chain.cut[:, ~chain.base.heavy] = 0.0
    g.generate(chain, out, "locked")
    tick = perf_counter()
    subprocess.run([python, "-B", str(HERE / "ablation22.py"), str(out), "single"], check=True)
    g.save(
        out / "receipt.json",
        dict(
            name="heavy_only",
            program=sha(Path(__file__)),
            measured_pool=prior["sha256"],
            elapsed_s=perf_counter() - t,
            energy_s=perf_counter() - tick,
            physical=sha(out / "physical.npz"),
        ),
    )


if __name__ == "__main__":
    folder = Path(sys.argv[1])
    if sys.argv[2] == "single":
        energy(folder)
    else:
        run(folder, sys.argv[2])
