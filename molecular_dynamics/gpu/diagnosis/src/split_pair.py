"""Exercise the real OpenMM interaction path on a single charged pair.

Preserve the Villin particle count, box, and PME split. Only two particles
carry charge. Compare the direct group, avoiding reciprocal and self terms.
"""
import csv
from pathlib import Path
import subprocess
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2]/'src'))
from bench import env

BASE = 'wg128-narrow-dual-wide-center-motion-rank'
# Dyadic spacing and x=0 avoid contamination by rounded displacements.
RADII = np.unique(np.r_[0.5+np.arange(-64, 65)*2.**-12,
                        [0.5-2.**-25, 0.5+2.**-24],
                        [0.25, 0.375, 0.625, 0.75, 0.875, 1.-2.**-20, 1., 1.+2.**-20]])


def single(name, probe=None):
    import openmm as mm
    from openmm import app, unit as u
    from os import environ

    g = app.GromacsGroFile('warm.gro')
    xyz = np.array(g.positions.value_in_unit(u.nanometer))
    system = mm.System()
    system.setDefaultPeriodicBoxVectors(*g.getPeriodicBoxVectors())
    nb = mm.NonbondedForce()
    nb.setNonbondedMethod(nb.PME)
    nb.setPMEParameters(3.12341327434, 42, 40, 36)
    nb.setCutoffDistance(1.)
    nb.setUseDispersionCorrection(False)
    nb.setForceGroup(1)
    nb.setReciprocalSpaceForceGroup(2)
    for i in range(len(xyz)):
        system.addParticle(12.)
        nb.addParticle(1. if i == 0 else -1. if i == 512 else 0., 0.3, 0.)
    system.addForce(nb)
    integrator = mm.VerletIntegrator(0.002)
    platform = mm.Platform.getPlatformByName('OpenCL')
    ctx = mm.Context(system, integrator, platform,
                     {'Precision':'single','UseCpuPme':'false','DeviceIndex':'0'})
    assert platform.getPropertyValue(ctx, 'DeviceName') == 'Apple M2 Pro'
    assert (Path(environ['OPENMM_PLUGIN_DIR'])/'libOpenMMOpenCL.dylib').resolve() in [
        Path(x).resolve() for x in mm.pluginLoadedLibNames]
    xyz[0] = [0., 1., 1.]
    if probe is not None:
        return probe(ctx, xyz, g.getPeriodicBoxVectors()[0][0].value_in_unit(u.nanometer))
    with open(name+'.csv', 'x') as f:
        w = csv.writer(f)
        w.writerow('sweep r_nm energy_kJ_mol force_kJ_mol_nm net_kJ_mol_nm'.split())
        for label, points in [('forward', RADII), ('reverse', RADII[::-1])]:
            for r in points:
                xyz[512] = [r, 1., 1.]
                ctx.setPositions(xyz)
                state = ctx.getState(forces=True, energy=True, groups={1})
                force = state.getForces(asNumpy=True)._value
                energy = state.getPotentialEnergy()._value
                assert np.isfinite(force).all() and np.isfinite(energy)
                if r >= 1.:
                    assert energy == 0. and not force.any()
                else:
                    assert force[0,0] > 0. and energy < 0.
                w.writerow([label, r, energy, force[0,0], np.linalg.norm(force.sum(axis=0))])


if __name__ == '__main__':
    if len(sys.argv) > 1:
        single(sys.argv[1])
    else:
        for name, suffix in (('pair_v2', ''), ('pair_far8', '-far8'), ('pair_wide', '-far8wide')):
            subprocess.run([sys.executable, __file__, name], env=env(BASE+suffix), check=True)
