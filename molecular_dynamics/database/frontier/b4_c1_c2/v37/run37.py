"""Perturb anchors independently. Test swaps without feeding the chain back."""

import csv
import hashlib
import json
import sys
from pathlib import Path
from time import perf_counter as now

import numpy as np
import transport37 as tr


def launch(name, root):
    import split27
    import worker31 as w

    mm = w.mm
    start = now()
    out = root / name
    out.mkdir(parents=True, exist_ok=False)
    ca, pairs, digest, gap, ids, bank, old = tr.inputs(name)
    raw = w.system(name, pairs + 1, ca)
    assert digest == hashlib.sha256(mm.XmlSerializer.serialize(raw).encode()).hexdigest()
    mass = np.array([raw.getParticleMass(i)._value for i in range(raw.getNumParticles())])
    bonds = []
    for k in range(raw.getNumConstraints()):
        a, b, r = raw.getConstraintParameters(k)
        if mass[a] < 2:
            a, b = b, a
        assert mass[b] < 2 < mass[a]
        bonds.append((a, b, r._value))
    p, h, length = np.array(sorted(bonds)).T
    p, h = p.astype(int), h.astype(int)
    assert len(h) == (mass < 2).sum()
    for i, force in enumerate(raw.getForces()):
        if isinstance(force, mm.CMMotionRemover):
            raw.removeForce(i)
            break
    it = split27.integrator(mm)
    ctx = mm.Context(raw, it, w.PLATFORM, dict(w.PROPS, Threads="1"))

    def coords():
        return ctx.getState(positions=True).getPositions(asNumpy=True)._value

    def clean(x):
        ctx.setPositions(x)
        ctx.applyConstraints(1e-9)
        return coords()

    def energy(x):
        ctx.setPositions(x)
        return ctx.getState(energy=True).getPotentialEnergy()._value

    anchors = np.array([clean(x) for x in bank])
    op = tr.Transport(anchors, p, h, mass)

    def state(x):
        return int(tr.f.label(tr.f.distances(x[ca], pairs)))

    assert [state(x) for x in anchors] == [1, -1]
    setup = now() - start
    records = []
    xs = []
    ys = []
    for k, a in enumerate(anchors):
        for j in range(10):
            seed, unif = tr.random(name, k, j)
            t = now()
            perturb = []
            if j < 8:
                ctx.setPositions(a)
                ctx.setVelocitiesToTemperature(320.0, seed)
                ctx.applyVelocityConstraints(1.0e-9)
                prev = 0
                for offset, steps in enumerate(tr.TIMES[:-1]):
                    it.step(steps - prev)
                    prev = steps
                    perturb.append((offset, coords()))
            else:
                perturb.append((4, clean(old[k, j - 8])))
            md = now() - t
            for i, (offset, x) in enumerate(perturb):
                t = now()
                s = state(x)
                y = op.apply(x, s) if s else x
                end = state(y)
                err = float(abs(op.apply(y, -s) - x).max()) if s else 0.0
                assert err < 1.0e-9
                e0, e1 = energy(x), energy(y)
                metric = op.metric(y) - op.metric(x)
                ratio = (e0 - e1) / tr.f.RT + metric
                assert np.isfinite([e0, e1, metric, ratio]).all()
                take = int(s * end == -1 and np.log(unif[offset]) < ratio)
                xs.append(x)
                ys.append(y)
                records.append(
                    dict(
                        k=k,
                        id=ids[k],
                        trial=j,
                        seed=seed if j < 8 else 0,
                        fs=tr.TIMES[offset],
                        s=s,
                        end=end,
                        e0=e0,
                        e1=e1,
                        metric=metric,
                        ratio=ratio,
                        u=unif[offset],
                        back=err,
                        accept=take,
                        md_s=md if i == 0 else 0.0,
                        move_s=now() - t,
                    )
                )
    np.savez_compressed(
        out / "shots.npz", x=xs, y=ys, anchors=anchors, mass=mass, p=p, h=h, length=length
    )
    with (out / "shots.csv").open("x") as fh:
        wr = csv.DictWriter(fh, records[0], lineterminator="\n")
        wr.writeheader()
        wr.writerows(records)
    info = dict(name=name, ids=ids, gap=gap, setup_s=setup, system=digest, total_s=now() - start)
    (out / "ledger.json").write_text(json.dumps(info, indent=2) + "\n")
    print(info, flush=True)


if __name__ == "__main__":
    for d in tr.f.DOMAINS:
        launch(d, Path(sys.argv[1]))
