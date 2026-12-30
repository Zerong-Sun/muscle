"""Pilot to bound numerical changes when substituting OpenMM's native OBC kernel."""

import json
from time import perf_counter

import numpy as np
import openmm as mm
from openmm import app, unit
from simulate import CONFIG, START


def native(system):
    index, custom = next(
        (i, f) for i, f in enumerate(system.getForces()) if isinstance(f, mm.CustomGBForce)
    )
    obc = mm.GBSAOBCForce()
    obc.setSolventDielectric(78.5)
    obc.setSoluteDielectric(1)
    obc.setNonbondedMethod(mm.GBSAOBCForce.NoCutoff)
    for i in range(custom.getNumParticles()):
        q, r, s = custom.getParticleParameters(i)
        obc.addParticle(q, r + 0.009, s / r)
    system.removeForce(index)
    system.addForce(obc)


def pilot():
    pdb = app.PDBFile(str(START))
    ff = app.ForceField(*CONFIG["force_field"])
    forces, energies = [], []
    for optimized in (False, True):
        system = ff.createSystem(
            pdb.topology, nonbondedMethod=app.NoCutoff, constraints=app.HBonds, removeCMMotion=True
        )
        if optimized:
            native(system)
        integrator = mm.LangevinMiddleIntegrator(320, 1, 0.002)
        integrator.setRandomNumberSeed(811091)
        integrator.setConstraintTolerance(1e-6)
        context = mm.Context(
            system, integrator, mm.Platform.getPlatformByName("CPU"), {"Threads": "1"}
        )
        context.setPositions(pdb.positions)
        context.applyConstraints(1e-6)
        context.setVelocitiesToTemperature(320, 811093)
        state = context.getState(getForces=True, getEnergy=True)
        forces.append(
            state.getForces(asNumpy=True).value_in_unit(unit.kilojoules_per_mole / unit.nanometer)
        )
        energies.append(state.getPotentialEnergy().value_in_unit(unit.kilojoules_per_mole))
        if optimized:
            t = perf_counter()
            integrator.step(1000)
            dt = perf_counter() - t
        del context
    print(
        json.dumps(
            dict(
                custom_kjmol=energies[0],
                native_kjmol=energies[1],
                relative_force_l2=np.linalg.norm(forces[1] - forces[0]) / np.linalg.norm(forces[0]),
                native_1000_s=dt,
            ),
            indent=2,
        )
    )


if __name__ == "__main__":
    pilot()
