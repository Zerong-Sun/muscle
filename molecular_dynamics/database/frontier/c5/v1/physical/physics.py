"""Paired, short-time response of the fixed Villin benchmark. No model fitting."""

import hashlib
import os
from pathlib import Path

import numpy as np
import openmm as mm
from openmm import app, unit

from .common import CFG, DATA, END, PROTEIN, STRIDE, TOTAL, WATER, ca_index, digest

INC = Path(os.environ.get("GMX_INC", "/opt/homebrew/share/gromacs/top"))
POS = unit.nanometer
VEL = POS / unit.picosecond


def templates():
    expected = {
        line.split()[1]: line.split()[0] for line in (DATA / "SHA256SUMS").read_text().splitlines()
    }
    if any(digest(DATA / k) != v for k, v in expected.items()):
        raise ValueError("source checksum mismatch")
    g = app.GromacsGroFile(str(DATA / "warm.gro"))
    t = app.GromacsTopFile(
        str(DATA / "topol.top"), periodicBoxVectors=g.getPeriodicBoxVectors(), includeDir=str(INC)
    )
    atoms = list(t.topology.atoms())
    if len(atoms) != TOTAL or [z.name for z in atoms[PROTEIN:WATER]] != ["Cl", "Cl"]:
        raise ValueError("solute boundary mismatch")
    if [r.name for r in atoms[WATER:]] != ["O", "H1", "H2"] * 2761:
        raise ValueError("water atom order")
    baseline = t.createSystem(
        nonbondedMethod=app.PME,
        nonbondedCutoff=1 * POS,
        constraints=app.HBonds,
        rigidWater=True,
        removeCMMotion=False,
        ewaldErrorTolerance=1e-5,
    )
    for f in baseline.getForces():
        if isinstance(f, mm.NonbondedForce):
            f.setPMEParameters(3.12341327434, 42, 40, 36)
    solute = app.Modeller(t.topology, g.positions)
    solute.delete(list(t.topology.residues())[35:])
    box = np.diag(g.getPeriodicBoxVectors().value_in_unit(POS))
    return baseline, solute.topology, g.getPositions(asNumpy=True).value_in_unit(POS), box


def model(topology, arm):
    ff = app.ForceField(*CFG["models"][arm])
    return ff.createSystem(
        topology, nonbondedMethod=app.NoCutoff, constraints=app.HBonds, removeCMMotion=False
    )


def frozen(template, group):
    s = mm.XmlSerializer.clone(template)
    move = np.zeros(TOTAL, bool)
    if group == "water":
        move[WATER:] = True
    elif group == "ion":
        move[PROTEIN:WATER] = True
    else:
        raise ValueError(group)
    for index in reversed(range(s.getNumConstraints())):
        a, b, _ = s.getConstraintParameters(index)
        if move[a] != move[b]:
            raise ValueError("constraint crosses mobile group")
        if not move[a]:
            s.removeConstraint(index)
    for k in np.flatnonzero(~move):
        s.setParticleMass(int(k), 0)
    return s


class Context:
    def __init__(self, system):
        if os.environ.get("OPENMM_PLUGIN_DIR"):
            raise RuntimeError("run only against the stock installation")
        self.integrator = mm.VerletIntegrator(CFG["step_ps"])
        self.integrator.setConstraintTolerance(1e-6)
        platform = mm.Platform.getPlatformByName("OpenCL")
        props = {"Precision": "single", "DeviceIndex": "0"}
        if system.usesPeriodicBoundaryConditions():
            props["UseCpuPme"] = "false"
        self.ctx = mm.Context(system, self.integrator, platform, props)
        self.info = {k: platform.getPropertyValue(self.ctx, k) for k in platform.getPropertyNames()}
        self.mass = np.array(
            [
                system.getParticleMass(k).value_in_unit(unit.dalton)
                for k in range(system.getNumParticles())
            ]
        )
        self.ca = ca_index()
        self.system_hash = hashlib.sha256(mm.XmlSerializer.serialize(system).encode()).hexdigest()

    def project(self, x):
        self.ctx.setPositions(x * POS)
        self.ctx.applyConstraints(1e-6)
        return self.ctx.getState(positions=True).getPositions(asNumpy=True).value_in_unit(POS)

    def start(self, x, v):
        self.ctx.setTime(0.0)
        self.ctx.setStepCount(0)
        self.ctx.setPositions(x * POS)
        self.ctx.setVelocities(v * VEL)
        self.ctx.applyVelocityConstraints(1e-6)

    def prepare(self, x, group, rng_seed):
        v = maxwell(self.mass, rng_seed)
        self.start(x, v)
        self.integrator.step(CFG[group + "_prep_steps"])
        final = self.ctx.getState(positions=True, energy=True)
        pos = final.getPositions(asNumpy=True).value_in_unit(POS)
        fixed = self.mass == 0
        if not np.isfinite(pos).all() or np.max(np.abs(pos[fixed] - x[fixed])) > 2e-6:
            raise ValueError("fixed particle moved")
        pos[fixed] = x[fixed]
        return pos, final.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)

    def shoot(self, x, v):
        self.start(x, v)
        s = self.ctx.getState(positions=True, velocities=True, energy=True)
        x0 = s.getPositions(asNumpy=True).value_in_unit(POS)[:PROTEIN].copy()
        v0 = s.getVelocities(asNumpy=True).value_in_unit(VEL)[:PROTEIN].copy()
        frames = []
        for _ in range(END // STRIDE):
            self.integrator.step(STRIDE)
            frames.append(
                self.ctx.getState(positions=True)
                .getPositions(asNumpy=True)
                .value_in_unit(POS)[self.ca]
            )
        final = self.ctx.getState(energy=True)
        energy = [
            e.value_in_unit(unit.kilojoule_per_mole)
            for state in (s, final)
            for e in (state.getPotentialEnergy(), state.getKineticEnergy())
        ]
        if not np.isfinite(energy).all() or not np.isfinite(frames).all():
            raise ValueError("nonfinite trajectory")
        return x0, v0, np.array(frames), energy


def maxwell(mass, rng_seed):
    # Velocities in nm/ps. The same draws are shared across each paired set.
    rng = np.random.default_rng(rng_seed)
    v = np.zeros((len(mass), 3))
    mobile = mass > 0
    v[mobile] = rng.normal(size=(mobile.sum(), 3)) * np.sqrt(
        0.00831446261815324 * CFG["temperature_K"] / mass[mobile, None]
    )
    return v
