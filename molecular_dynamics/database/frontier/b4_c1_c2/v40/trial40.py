"""Fresh paired unbiased relaxation after the frozen V38 Metropolis update."""

import hashlib
import json
import sys
from pathlib import Path
from time import perf_counter as now

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "v38"))
import frame38 as m  # noqa: E402

tr = m.tr


def draws(name, k, j):
    rng = np.random.default_rng([2026123140, tr.f.DOMAINS.index(name), k, j])
    return [int(x) for x in rng.integers(1, 2147483647, size=3)], float(rng.random())


def run(name, root):
    import split27 as split
    import worker31 as w

    start = now()
    mm = w.mm
    out = root / name
    out.mkdir(exist_ok=False, parents=True)
    ca, pairs, digest, gap, ids, bank, _ = tr.inputs(name)
    top, _ = w.load_domain(w.r.RAW, name)
    bonds = np.array([[i.index, j.index] for i, j in top.bonds()])
    raw = w.system(name, pairs + 1, ca)
    xml = mm.XmlSerializer.serialize(raw)
    assert digest == hashlib.sha256(xml.encode()).hexdigest()
    ref = mm.XmlSerializer.deserialize(xml)
    for i, force in enumerate(ref.getForces()):
        if isinstance(force, mm.CMMotionRemover):
            ref.removeForce(i)
            break
    it = split.integrator(mm)
    ctx = mm.Context(ref, it, w.PLATFORM, dict(w.PROPS, Threads="1"))

    def pos():
        return ctx.getState(positions=True).getPositions(asNumpy=True)._value

    def anchor(x):
        ctx.setPositions(x)
        ctx.applyConstraints(1e-9)
        return pos()

    def label(x):
        return int(tr.f.label(tr.f.distances(x[ca], pairs)))

    anchors = np.array([anchor(a) for a in bank])
    setup = now() - start
    t = now()
    mass = np.array([raw.getParticleMass(i)._value for i in range(raw.getNumParticles())])
    constraints = []
    for i in range(raw.getNumConstraints()):
        a, b, _ = raw.getConstraintParameters(i)
        if mass[a] < 2:
            a, b = b, a
        assert mass[a] > 2 > mass[b]
        constraints.append((a, b))
    p, h = np.array(sorted(constraints)).T
    assert len(h) == (mass < 2).sum()
    op = m.Local(anchors, p, h, mass, bonds)
    fit = now() - t

    def md(x, velocity, noise):
        tic = now()
        integ = mm.LangevinMiddleIntegrator(320.0, 1.0, 0.002)
        integ.setRandomNumberSeed(noise)
        integ.setConstraintTolerance(1e-6)
        c = mm.Context(raw, integ, w.PLATFORM, w.PROPS)
        c.setPositions(x)
        c.applyConstraints(1.0e-6)
        c.setVelocitiesToTemperature(320.0, velocity)
        c.applyVelocityConstraints(1.0e-6)
        path = []
        thermo = []
        for idx in range(6):
            if idx:
                integ.step(50)
            state = c.getState(energy=True, positions=True)
            y = state.getPositions(asNumpy=True)._value
            path.append(y[ca])
            thermo.append([state.getPotentialEnergy()._value, state.getKineticEnergy()._value])
        del c, integ
        assert np.isfinite(thermo).all() and np.isfinite(y).all() and np.isfinite(path).all()
        return path, y, thermo, now() - tic

    records = []
    xs = []
    proposed = []
    paths = np.empty((16, 2, 6, len(ca), 3))
    ends = np.empty((16, 2, *anchors[0].shape))
    thermo = np.empty((16, 2, 6, 2))
    for i in range(16):
        k, j = divmod(i, 8)
        mark = now()
        seeds, u = draws(name, k, j)
        ctx.setPositions(anchors[k])
        ctx.setVelocitiesToTemperature(320.0, seeds[0])
        ctx.applyVelocityConstraints(1.0e-9)
        it.step(4)
        x = pos()
        xs.append(x)
        s = label(x)
        warm = now() - mark
        mark = now()
        e0 = ctx.getState(energy=True).getPotentialEnergy()._value
        y = op.apply(x, s) if s else x
        err = float(abs(op.apply(y, -s) - x).max()) if s else 0.0
        end = label(y)
        ctx.setPositions(y)
        e1 = ctx.getState(energy=True).getPotentialEnergy()._value
        volume = op.metric(y) - op.metric(x)
        ratio = (e0 - e1) / tr.f.RT + volume
        assert np.isfinite([e0, e1, ratio, err]).all()
        take = int(end * s == -1 and err < 1e-9 and np.log(u) < ratio)
        proposed.append(y)
        proposal = now() - mark
        cost = [0.0, 0.0]
        for arm in [i % 2, 1 - i % 2]:
            paths[i, arm], ends[i, arm], thermo[i, arm], cost[arm] = md(
                y if arm and take else x, *seeds[1:]
            )
        records.append(
            dict(
                k=k,
                j=j,
                id=ids[k],
                seeds=seeds,
                u=u,
                s=s,
                end=end,
                back=err,
                e0=e0,
                e1=e1,
                volume=volume,
                ratio=ratio,
                take=take,
                warm_s=warm,
                proposal_s=proposal,
                md_s=cost,
            )
        )
        print(name, i, take, round(now() - start, 1), flush=True)
    np.savez_compressed(
        out / "trial.npz", x=xs, y=proposed, paths=paths, ends=ends, thermo=thermo, anchors=anchors
    )
    info = dict(
        domain=name,
        openmm=mm.__version__,
        digest=digest,
        ids=ids,
        gap=gap,
        records=records,
        setup_s=setup,
        fit_s=fit,
        total_s=now() - start,
    )
    (out / "ledger.json").write_text(json.dumps(info, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    for d in tr.f.DOMAINS:
        run(d, Path(sys.argv[1]))
