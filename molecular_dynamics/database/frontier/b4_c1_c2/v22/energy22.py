"""Independent, unguided, single-point force/energy evaluation of every raw node."""

import hashlib
import json
import sys
from pathlib import Path
from time import perf_counter

START = perf_counter()
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "v18"))
import numpy as np  # noqa: E402
import physical18 as md  # noqa: E402
from openmm import unit  # noqa: E402


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def score(out):
    mm = md.mm
    pool = json.loads((out / "pool.json").read_text())
    assert pool["sha256"] == digest(out / "pool.npz")
    ref, ca, top, system = md.prep()
    labels = [f"{a.index}.{a.residue.name}{a.residue.index}.{a.name}" for a in top.atoms()]
    names = []
    for k, f in enumerate(system.getForces()):
        names.append(type(f).__name__)
        f.setForceGroup(k)
    assert "CustomBondForce" not in names and len(names) == len(set(names))
    properties = dict(Threads="1", DeterministicForces="true")
    ctx = mm.Context(system, mm.VerletIntegrator(0.002), md.PLAT, properties)
    raw = mm.XmlSerializer.serialize(system).encode()
    shape = (3, 16, 5)
    components = np.empty((*shape, len(names)))
    potential = np.empty(shape)
    largest = np.empty(shape)
    largest_atom = np.empty(shape, dtype=int)
    force_rms = np.empty(shape)
    times = []
    hashes = {}
    for arm, prefix in enumerate(("", "locked_", "control_")):
        t = perf_counter()
        file = out / f"{prefix}paths.npz"
        archive = json.loads((out / f"{prefix}geometry.json").read_text())
        hashes[file.name] = digest(file)
        assert archive["sha256"] == hashes[file.name]
        with np.load(file) as data:
            paths = data["paths"]
            np.testing.assert_array_equal(ca, data["ca"])
        for i, j in np.ndindex(16, 5):
            if j == 0:
                np.testing.assert_allclose(paths[i, j], ref, atol=1.0e-12, rtol=0)
            ctx.setPositions(paths[i, j])
            state = ctx.getState(energy=True, forces=True)
            E = unit.kilojoule_per_mole
            force = state.getForces(asNumpy=True).value_in_unit(E / unit.nanometer)
            mag = np.linalg.norm(force, axis=1)
            largest[arm, i, j] = mag.max()
            largest_atom[arm, i, j] = mag.argmax()
            force_rms[arm, i, j] = np.sqrt(np.mean(mag**2))
            potential[arm, i, j] = state.getPotentialEnergy().value_in_unit(E)
            for k in range(len(names)):
                components[arm, i, j, k] = (
                    ctx.getState(energy=True, groups={k}).getPotentialEnergy().value_in_unit(E)
                )
        times.append(perf_counter() - t)
    np.testing.assert_allclose(potential, components.sum(-1), rtol=1.0e-9, atol=2e-5)
    assert all(np.isfinite(arr).all() for arr in (force_rms, largest, potential, components))
    np.testing.assert_allclose(potential[:, :, 0], potential[0, 0, 0], atol=1.0e-7)
    path = out / "physical.npz"
    with path.open("xb") as stream:
        np.savez_compressed(
            stream,
            arms=["joint", "locked", "control"],
            components=components,
            potential=potential,
            max_force=largest,
            atom=largest_atom,
            rms_force=force_rms,
            names=names,
            labels=labels,
        )
    with (out / "physical.json").open("x") as stream:
        json.dump(
            dict(
                program=digest(Path(__file__)),
                version=mm.__version__,
                platform=md.PLAT.getName(),
                properties=properties,
                paths=hashes,
                system_sha=hashlib.sha256(raw).hexdigest(),
                unit_energy="kJ/mol",
                unit_force="kJ/(mol nm)",
                single_points=240,
                propagation_steps=0,
                archive=digest(path),
                arm_s=times,
                total_s=perf_counter() - START,
            ),
            stream,
            indent=2,
            allow_nan=False,
        )


if __name__ == "__main__":
    score(Path(sys.argv[1]))
