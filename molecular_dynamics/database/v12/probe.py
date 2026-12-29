"""Static numerical screens on V11 frames archived by the V12 study. No integration."""
import csv
import math
import os
from pathlib import Path
import sys

import numpy as np
import openmm as mm
from openmm import app, unit as u

ROOT = Path(__file__).resolve().parents[2]
INPUT = ROOT / 'data/v1'
ARCHIVE = ROOT / 'gpu/diagnosis/results/v12'
ALPHA = 3.12341327434
GRID = (42, 40, 36)
CASES = [
    ('base', 1., ALPHA, GRID),
    ('cut_only', .8, ALPHA, GRID),
    ('resplit_only', .8, ALPHA/.8, GRID),
    ('r90', .9, ALPHA/.9, (48, 45, 40)),
    ('r80', .8, ALPHA/.8, (54, 50, 45)),
    ('r80_fine', .8, ALPHA/.8, (64, 60, 50)),
    ('r65', .65, ALPHA/.65, (66, 63, 56)),
    ('r65_fine', .65, ALPHA/.65, (80, 72, 64)),
    # Further exploratory sweeps after observing the first eight rows.
    *((f'sweep_{r:g}_{scale:g}_{grid[0]}', r, scale/r, grid)
      for r, grid in [(1., GRID), (.95, GRID), (.95, (45, 42, 36)), (.9, (48, 45, 40)),
                      (.85, (50, 48, 40)), (.8, (54, 50, 45)), (.8, (56, 54, 45))]
      for scale in (2.85, 2.95, 3.05)),
    # Check whether extra mesh points also reduce energy scatter.
    *((f'refine_{r:g}_{scale:g}_{grid[0]}', r, scale/r, grid)
      for r, grid in [(.95, (45, 42, 40)), (.95, (48, 45, 40)), (.9, (50, 48, 45)),
                      (.9, (54, 50, 45)), (.8, (60, 54, 48)), (.8, (64, 60, 50))]
      for scale in (3.15, 3.2, 3.25, 3.3)),
    ('tight', 1.4, 3.7, (108, 100, 90)),
    ('check', 1.5, 3.85, (128, 120, 108)),
]


def evaluate(system, coords):
    integrator = mm.VerletIntegrator(.002)
    ctx = mm.Context(system, integrator, mm.Platform.getPlatformByName('Reference'))
    forces, energies = [], []
    for x in coords:
        ctx.setPositions(x)
        state = ctx.getState(forces=True, energy=True)
        forces.append(state.getForces(asNumpy=True).value_in_unit(u.kilojoule_per_mole/u.nanometer))
        energies.append(state.getPotentialEnergy().value_in_unit(u.kilojoule_per_mole))
    return np.array(forces), np.array(energies)


def count_pairs(coords, box, nb):
    # Unordered non-exception site pairs. This counts mathematical work, not GPU lanes.
    n = coords.shape[1]
    params = [nb.getParticleParameters(i) for i in range(n)]
    q = np.array([p[0].value_in_unit(u.elementary_charge) != 0 for p in params])
    lj = np.array([p[2].value_in_unit(u.kilojoule_per_mole) != 0 for p in params])
    eligible = np.triu(np.ones((n, n), bool), 1)
    for k in range(nb.getNumExceptions()):
        i, j = nb.getExceptionParameters(k)[:2]
        eligible[min(i,j), max(i,j)] = False
    for x in coords:
        counts = {r: np.zeros(3, dtype=int) for r in (1., .95, .9, .85, .8, .65)}
        for i in range(0, n, 128):
            end = min(i+128, n)
            d2 = np.zeros((end-i, n-i))
            for axis, length in enumerate(box):
                d = x[i:end, None, axis] - x[None, i:, axis]
                d -= length*np.rint(d/length)
                d2 += d*d
            a, b = np.nonzero((d2 < 1.) & eligible[i:end, i:])
            dsq = d2[a,b]
            charge = q[a+i] & q[b+i]
            disp = lj[a+i] & lj[b+i]
            for r, c in counts.items():
                keep = (dsq < r*r) & charge
                c += [keep.sum(), disp.sum(), (keep | disp).sum()]
        yield counts


def metrics(df, de, ref):
    scale = np.linalg.norm(ref)
    ratios = np.linalg.norm(df.reshape(len(df), -1), axis=1)/np.linalg.norm(ref.reshape(len(df), -1), axis=1)
    return [np.linalg.norm(df)/scale, max(ratios), abs(df).max(), np.mean(de), np.std(de), abs(de).max()]


def write(out, name, header, rows):
    with (out / name).open('x', newline='') as f:
        w = csv.writer(f, lineterminator='\n')
        w.writerow(header)
        w.writerows(rows)


def main(out):
    out.mkdir(parents=True, exist_ok=True)
    gro = app.GromacsGroFile(str(INPUT/'warm.gro'))
    top = app.GromacsTopFile(str(INPUT/'topol.top'), periodicBoxVectors=gro.getPeriodicBoxVectors(),
                            includeDir=os.environ['GMX_INC'])
    s = top.createSystem(nonbondedMethod=app.PME, nonbondedCutoff=1*u.nanometer,
                         constraints=app.HBonds, rigidWater=True, ewaldErrorTolerance=1e-5)
    nb = next(f for f in s.getForces() if isinstance(f, mm.NonbondedForce))
    nb.setPMEParameters(ALPHA, *GRID)
    with np.load(ARCHIVE/'readings.npz') as a:
        coords = a['coord']
        f0 = a[str(a['reference_full'])]
        e0 = a['reference_energy_full']
        gpu = a[str(a['close_full'])]
        gpu_energy = a['close_energy_full']
    assert coords.shape == (9, 8867, 3) and nb.getNumExceptions() == 11469
    f, e = evaluate(s, coords)
    np.testing.assert_allclose(f, f0, atol=1e-7, rtol=0)
    np.testing.assert_allclose(e, e0, atol=1e-6, rtol=0)
    header = 'relative_L2,worst_frame_L2,max_component,mean_dU,sd_dU,max_abs_dU'.split(',')
    rows = []
    for key, x in [('fp32', coords.astype('f').astype('d')),
                   *((f'1e-{p}_nm', np.round(coords, p)) for p in range(3, 8))]:
        f, e = evaluate(s, x)
        rows.append([key, abs(x-coords).max(), *metrics(f-f0, e-e0, f0)])
    write(out, 'rounding.csv', ['coordinates','max_dx_nm',*header], rows)
    box = np.asarray([v.value_in_unit(u.nanometer) for v in s.getDefaultPeriodicBoxVectors()])
    assert np.array_equal(box, np.diag(box.diagonal())) and min(box.diagonal()) > 3.
    counts = list(count_pairs(coords, box.diagonal(), nb))
    write(out, 'pairs.csv', ['seed','step','q_cut_nm','q_pairs','lj_pairs','union_pairs'],
          ([101*(1+i//3), (1,250,500)[i%3], r, *c] for i,frame in enumerate(counts) for r,c in frame.items()))
    # Subtract the original charge-only contribution, leaving LJ, bonded terms and exceptions fixed.
    charge_system = mm.System()
    charge_system.setDefaultPeriodicBoxVectors(*s.getDefaultPeriodicBoxVectors())
    coul = mm.XmlSerializer.clone(nb)
    for i in range(s.getNumParticles()):
        charge_system.addParticle(s.getParticleMass(i))
        coul.setParticleParameters(i, *nb.getParticleParameters(i)[:2], 0)
    for i in range(nb.getNumExceptions()):
        coul.setExceptionParameters(i, *nb.getExceptionParameters(i)[:4], 0)
    coul.setUseDispersionCorrection(False)
    charge_system.addForce(coul)
    measured = {}
    for arm, r, alpha, grid in CASES:
        coul.setCutoffDistance(r)
        coul.setPMEParameters(alpha, *grid)
        measured[arm] = evaluate(charge_system, coords)
    fq, eq = measured['tight']
    ref = f0 - measured['base'][0] + fq
    rows = []
    for arm, r, alpha, grid in CASES:
        f, e = measured[arm]
        rows.append([arm, r, alpha, *grid, math.prod(grid)/math.prod(GRID), *metrics(f-fq, e-eq, ref)])
    write(out, 'reference.csv', ['arm',*header], [
        ['V12_vs_base', *metrics(gpu-f0, gpu_energy-e0, f0)],
        ['V12_vs_tight', *metrics(gpu-ref, gpu_energy-e0+measured['base'][1]-eq, ref)],
    ])
    write(out, 'pme.csv', ['arm','q_cut_nm','alpha_nm_inv','nx','ny','nz','grid_ratio',*header], rows)
    print('Reference', mm.version.version, 'NumPy', np.__version__, '9 frames matched')


if __name__ == '__main__':
    main(Path(sys.argv[1]))
