"""Post-hoc physical diagnosis on state-changing proposals, without relaxation."""

import csv
import sys
from pathlib import Path

import numpy as np
import torsion20 as m


def components(path):
    import physical18 as md

    mm = md.mm
    ref, ca, top, raw = md.prep()
    atoms = list(top.atoms())
    names = []
    for i, f in enumerate(raw.getForces()):
        f.setForceGroup(i)
        names.append(type(f).__name__)
    nonbond = raw.getForce(names.index("NonbondedForce"))
    owner = np.array([a.element.symbol == "H" for a in atoms])
    ii, jj = np.triu_indices(len(ref), 1)
    allowed = np.ones((len(ref), len(ref)), bool)
    for i in range(nonbond.getNumExceptions()):
        a, b, *_ = nonbond.getExceptionParameters(i)
        allowed[a, b] = allowed[b, a] = False
    ii, jj = ii[allowed[ii, jj]], jj[allowed[ii, jj]]
    ctx = mm.Context(raw, mm.VerletIntegrator(0.002), md.PLAT, dict(md.PROPS, Threads="1"))

    def potential(x):
        ctx.setPositions(x)
        return np.array(
            [
                ctx.getState(energy=True, groups={k}).getPotentialEnergy()._value
                for k in range(len(names))
            ]
        )

    def label(i):
        a = atoms[i]
        return f"{a.residue.name}{a.residue.index}.{a.name}"

    rows = []
    with np.load(m.HERE / "results/potentials.npz") as f:
        diff = f["energy"] - f["start"][:, None, None, None]
    for idx, x, y, *_ in m.moves(m.source()):
        t, si, k, di = idx
        if t >= 32 or si != 1 or m.prev.state(x, ca) * m.prev.state(y, ca) != -1:
            continue
        delta = potential(y) - potential(x)
        np.testing.assert_allclose(sum(delta), diff[idx], atol=1.0e-5, rtol=1.0e-7)
        d = np.linalg.norm(y[ii] - y[jj], axis=1)
        near = d.argmin()
        i, j = ii[near], jj[near]
        rows.append(
            dict(
                frame=t,
                channel=k,
                sign=1 - 2 * di,
                first=label(i),
                second=label(j),
                has_H=int(owner[i] or owner[j]),
                nm=d[near],
                **dict(zip(names, delta, strict=True)),
            )
        )
    with path.open("x") as f:
        w = csv.DictWriter(f, rows[0], lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


if __name__ == "__main__":
    components(Path(sys.argv[1]))
