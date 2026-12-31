"""Exploratory V8. Only A, chemistry, and three contact indices enter production."""

import hashlib
import json
import os
import subprocess
import sys
from pathlib import Path
from time import perf_counter

import numpy as np

HERE = Path(__file__).resolve().parent
SRC = HERE.parents[1]
INTERNAL = SRC / "internal"
A = SRC / "b2/v1/inputs/1gcyA02.npz"
OUT = HERE / "results/1gcyA02"
ROOT = 2026123088
PAIRS = np.array([[25, 51], [26, 51], [28, 51]]) - 1
TARGETS = (0.70, 0.82, 0.98, 1.12)
ORDER = [
    (b, k)
    for b in range(4)
    for k in (("direct", "generate") if b % 2 == 0 else ("generate", "direct"))
]


def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def read(p):
    return json.loads(p.read_text())


def save(p, x):
    with p.open("x") as f:
        json.dump(x, f, indent=2, allow_nan=False)
        f.write("\n")


def source():
    if not __debug__:
        raise ValueError("assertions required")
    assert digest(A) == "e2448386a4bab4cc1f9b682754f0678ef8ad635789922a7c3fe842066f3fd899"
    assert digest(HERE / "PROTOCOL.md") == (HERE / "protocol.sha256").read_text().split()[0]
    files = (
        A,
        INTERNAL / "data/1gcyA02.pdb",
        INTERNAL / "data/1gcyA02.bonds",
        INTERNAL / "system_md.py",
        HERE / "PROTOCOL.md",
        HERE / "trial.py",
    )
    return {str(k.relative_to(SRC)): digest(k) for k in files}


def seed(b, arm, slot, rep, kind):
    return (
        int(
            np.random.SeedSequence(
                [ROOT, b, int(arm == "generate"), slot, rep, kind]
            ).generate_state(1)[0]
        )
        % 2147483646
        + 1
    )


def make_system(mm, app, top, ca):
    ff = app.ForceField("amber14/protein.ff14SB.xml", "implicit/obc2.xml")
    xml = ff.createSystem(
        top, nonbondedMethod=app.NoCutoff, constraints=app.HBonds, removeCMMotion=True
    )
    raw = mm.XmlSerializer.clone(xml)
    (idx,) = [i for i, f in enumerate(raw.getForces()) if isinstance(f, mm.CustomGBForce)]
    obc = raw.getForce(idx)
    assert [obc.getPerParticleParameterName(i) for i in range(3)] == ["charge", "or", "sr"]
    fast = mm.GBSAOBCForce()
    fast.setSoluteDielectric(1.0)
    fast.setSolventDielectric(78.5)
    for j in range(raw.getNumParticles()):
        q, r, sr = obc.getParticleParameters(j)
        fast.addParticle(q, r + 0.009, sr / r)
    raw.removeForce(idx)
    raw.addForce(fast)
    steer = mm.XmlSerializer.clone(raw)
    bridge = mm.CustomBondForce("3000*(r-target)^2")
    bridge.addGlobalParameter("target", TARGETS[0])
    for i, j in ca[PAIRS]:
        bridge.addBond(int(i), int(j), [])
    steer.addForce(bridge)
    return xml, raw, steer


def execute(folder, b, arm):
    start = perf_counter()
    sys.path.insert(0, str(INTERNAL))
    from system_md import app, load_domain, mm

    source()
    assert mm.__version__ == "8.6.1"
    top, _ = load_domain(INTERNAL / "data", "1gcyA02")
    with np.load(A) as f:
        x = f["x0"]
        ca = f["ca"]
    np.testing.assert_array_equal(ca, [at.index for at in top.atoms() if at.name == "CA"])
    assert x.shape == (797, 3) and len(ca) == 56
    xml, raw, steer = make_system(mm, app, top, ca)
    dof = 3 * 797 - raw.getNumConstraints() - 3
    platform = mm.Platform.getPlatformByName("CPU")
    props = {"Threads": "2", "DeterministicForces": "true"}

    def context(sys, initial, slot, rep):
        it = mm.LangevinMiddleIntegrator(320.0, 1.0, 0.002)
        it.setRandomNumberSeed(seed(b, arm, slot, rep, 0))
        it.setConstraintTolerance(1e-6)
        ctx = mm.Context(sys, it, platform, props)
        ctx.setPositions(initial)
        ctx.applyConstraints(1e-6)
        ctx.setVelocitiesToTemperature(320.0, seed(b, arm, slot, rep, 1))
        ctx.applyVelocityConstraints(1e-6)
        return ctx, it

    def calibration(sys):
        c, _ = context(sys, x, 0, 3)
        state = c.getState(energy=True, forces=True)
        return state.getPotentialEnergy()._value, state.getForces(asNumpy=True)._value

    e0, f0 = calibration(xml)
    e1, f1 = calibration(raw)
    delta = float(abs(e1 - e0))
    relative = float(np.linalg.norm(f1 - f0) / np.linalg.norm(f0))
    assert delta <= 0.05 and relative <= 1e-5
    setup = perf_counter()
    guided = arm == "generate"
    candidates = np.repeat(x[None], 4, axis=0)
    guide_frames = []
    if guided:
        cg, ig = context(steer, x, 0, 2)
        for idx, goal in enumerate(TARGETS):
            cg.setParameter("target", goal)
            for _ in range(2):
                ig.step(50)
                candidate = cg.getState(positions=True).getPositions(asNumpy=True)._value
                guide_frames.append(candidate[ca])
            candidates[idx] = candidate
        del cg, ig
    generated = perf_counter()
    distances = np.linalg.norm(
        candidates[:, ca[PAIRS[:, 0]]] - candidates[:, ca[PAIRS[:, 1]]], axis=-1
    )
    assert np.isfinite(candidates).all()
    # Record screening result but charge and correct even an initially closed candidate.
    opened = (distances >= 0.83).all(1)
    screened = perf_counter()
    n = 12 if guided else 13
    paths = np.empty((4, 2, n + 1, len(ca), 3), np.float32)
    thermo = np.empty((4, 2, n + 1, 2))
    ends = np.empty((4, 2, *x.shape), np.float32)
    costs = []
    for j, r in np.ndindex(4, 2):
        t = perf_counter()
        ctx, it = context(raw, candidates[j], j, r)
        for k in range(n + 1):
            if k:
                it.step(50)
            state = ctx.getState(positions=True, energy=True)
            pos = state.getPositions(asNumpy=True)._value
            assert np.isfinite(pos).all()
            paths[j, r, k] = pos[ca]
            thermo[j, r, k] = [
                state.getPotentialEnergy()._value,
                2 * state.getKineticEnergy()._value / (0.00831446261815324 * dof),
            ]
        ends[j, r] = pos
        del ctx, it
        costs.append(perf_counter() - t)
    assert np.isfinite(thermo).all()
    end = perf_counter()
    path = folder / f"{arm}-{b}.npz"
    with path.open("xb") as f:
        np.savez_compressed(
            f,
            paths=paths,
            thermo=thermo,
            ends=ends,
            candidates=candidates,
            guide=np.asarray(guide_frames, dtype=np.float32).reshape(-1, len(ca), 3),
            opened=opened,
            distances=distances,
        )
    save(
        path.with_suffix(".json"),
        dict(
            arm=arm,
            block=b,
            digest=digest(path),
            steps=5200,
            context="CPU",
            props=props,
            openmm=mm.__version__,
            numpy=np.__version__,
            energy_diff=delta,
            force_relative=relative,
            system=hashlib.sha256(mm.XmlSerializer.serialize(raw).encode()).hexdigest(),
            setup_s=setup - start,
            generate_s=generated - setup,
            screen_s=screened - generated,
            unbiased_s=end - screened,
            segment_s=costs,
            archive_s=perf_counter() - end,
        ),
    )


def launch(folder):
    start = perf_counter()
    folder.mkdir(exist_ok=False, parents=True)
    freeze = folder / "freeze.json"
    save(freeze, dict(source=source(), order=ORDER, seed=ROOT, python=sys.version))
    env = dict(
        os.environ,
        OPENMM_CPU_THREADS="2",
        VECLIB_MAXIMUM_THREADS="1",
        OPENBLAS_NUM_THREADS="1",
        OMP_NUM_THREADS="1",
        PYTHONDONTWRITEBYTECODE="1",
    )
    ledger = []
    for b, arm in ORDER:
        t = perf_counter()
        subprocess.run(
            [sys.executable, "-B", __file__, str(folder), str(b), arm], env=env, check=True
        )
        seconds = perf_counter() - t
        print(arm, b, seconds, flush=True)
        ledger.append(
            dict(arm=arm, block=b, seconds=seconds, sha=digest(folder / f"{arm}-{b}.json"))
        )
    save(
        folder / "wall.json",
        dict(ledger=ledger, freeze=digest(freeze), elapsed_s=perf_counter() - start),
    )


if __name__ == "__main__":
    if len(sys.argv) == 4:
        execute(Path(sys.argv[1]), int(sys.argv[2]), sys.argv[3])
    else:
        launch(OUT if len(sys.argv) == 1 else Path(sys.argv[1]))
