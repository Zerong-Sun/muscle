"""Prepare transport anchors, then stress-test them on V18 endpoints."""

import csv
import hashlib
import json
import sys
from pathlib import Path
from time import perf_counter as now

import numpy as np
import transport19 as m


def save(p, rows):
    with p.open("x") as f:
        w = csv.DictWriter(f, rows[0], lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def run(out):
    t = now()
    out.mkdir(exist_ok=False)
    sys.path.insert(0, str(m.V18.parent))
    import physical18 as md

    mm = md.mm
    ref, ca, top, raw = md.prep()
    props = dict(md.PROPS, Threads="1")
    ctx = mm.Context(raw, mm.VerletIntegrator(0.002), md.PLAT, props)
    a = md.relax(ctx, ref)
    owner = np.arange(len(a))
    for atom, b in top.bonds():
        if atom.element.symbol == "H":
            owner[atom.index] = b.index
        if b.element.symbol == "H":
            owner[b.index] = atom.index
    bonds = np.array(
        [raw.getConstraintParameters(i)[:2] for i in range(raw.getNumConstraints())], int
    )
    assert np.array_equal(owner[owner], owner)
    assert (owner[bonds[:, 0]] == owner[bonds[:, 1]]).all()
    ids = [
        p["id"]
        for p in json.loads((m.V18 / "screen.json").read_text())["records"]
        if p["ok"] and p["min_nm"] >= 0.83
    ]
    with np.load(m.V18 / "corrected.npz") as b:
        starts = dict(zip(b["ids"], b["starts"], strict=True))
    anchors = np.array([a] + [starts[i] for i in ids])
    R, D = m.maps(a, anchors[1:], owner)
    assert m.state(a, ca) == -1 and all(m.state(x, ca) == 1 for x in anchors[1:])
    with np.load(m.V18 / "direct.npz") as u, np.load(m.V18 / "deep.npz") as v:
        xs = np.concatenate((u["ends"], v["ends"], anchors))
        ref_ca = u["paths"][:, 0]
        np.testing.assert_allclose(ref_ca, np.broadcast_to(ref_ca[0], ref_ca.shape))
        gap = float(abs(ref_ca[0] - a[ca]).max())
    bundle = dict(inputs=xs, ca=ca, owner=owner, bonds=bonds, anchors=anchors, channels=ids)

    def potential(x):
        ctx.setPositions(x)
        return ctx.getState(energy=True).getPotentialEnergy()._value

    setup = now()
    e0 = np.array([potential(x) for x in xs])
    energies = np.empty((len(xs), len(m.SCALES), len(D), 2))
    for i, s, k, d in np.ndindex(energies.shape):
        y = m.transform(xs[i], owner, R[s, k], D[k], m.SCALES[s], 1 - 2 * d)
        energies[i, s, k, d] = potential(y)
    finish = now()
    rows, summary, after = m.evaluate(bundle, e0, energies)
    save(out / "proposals.csv", rows)
    save(out / "frames.csv", summary)
    np.savez_compressed(out / "data.npz", **bundle, before=e0, energies=energies, after=after)
    meta = dict(
        physics=mm.__version__,
        numpy=np.__version__,
        cpu=props,
        independent_A_max_ca_gap_nm=gap,
        setup_s=setup - t,
        energies_s=finish - setup,
        total_s=now() - t,
        inputs={
            p: hashlib.sha256((m.V18 / p).read_bytes()).hexdigest()
            for p in ("corrected.npz", "direct.npz", "deep.npz", "screen.json")
        },
    )
    (out / "costs.json").write_text(json.dumps(meta, indent=2) + "\n")


if __name__ == "__main__":
    run(Path(sys.argv[1]))
