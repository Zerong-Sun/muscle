"""Run online proposals first, then perform a separate enumeration audit."""

import csv
import hashlib
import json
import sys
from pathlib import Path
from time import perf_counter as now

import numpy as np
from kernel15 import SEED, N, draw, evaluate

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
INTERNAL = ROOT.parent / "internal"
A = ROOT.parent / "b2/v1/inputs/1gcyA02.npz"
BANK = ROOT / "v11/results/1gcyA02"
FILES = [A] + [BANK / f"generate-{i}.npz" for i in range(4)]


def orbit(top):
    residue = list(top.residues())[51]
    assert residue.name == "GLN"
    at = {a.name: a.index for a in residue.atoms()}
    b, g = at["CB"], at["CG"]
    graph = [set() for _ in top.atoms()]
    for x, y in top.bonds():
        graph[x.index].add(y.index)
        graph[y.index].add(x.index)
    graph[g].remove(b)
    move = {g}
    stack = [g]
    while stack:
        i = stack.pop()
        for j in graph[i] - move:
            move.add(j)
            stack.append(j)
    if b in move or not move <= set(at.values()):
        raise ValueError("not a free sidechain rotor")
    return b, g, np.array(sorted(move - {g}))


def rotate(x, rot, angle):
    b, g, idx = rot
    y = x.copy()
    v = x[g] - x[b]
    v = v / np.linalg.norm(v)
    r = x[idx] - x[g]
    y[idx] = (
        x[g]
        + np.cos(angle) * r
        + np.sin(angle) * np.cross(v, r)
        + (1 - np.cos(angle)) * (r @ v)[:, None] * v
    )
    return y


def inputs():
    with np.load(A) as f:
        ca = f["ca"]
        xs = [f["x0"]]
    for path in FILES[1:]:
        with np.load(path) as f:
            xs.extend(f["candidates"])
    return np.stack(xs), ca


def setup():
    sys.path[:0] = [str(INTERNAL), str(ROOT / "v8")]
    from system_md import app, load_domain, mm
    from trial import make_system

    xs, ca = inputs()
    top, _ = load_domain(INTERNAL / "data", "1gcyA02")
    assert mm.__version__ == "8.6.1"
    assert xs.shape == (17, 797, 3)
    assert list(ca) == [a.index for a in top.atoms() if a.name == "CA"]
    return xs, ca, top, make_system(mm, app, top, ca)[1], mm


def run(out):
    out.mkdir(exist_ok=False)
    start = now()
    xs, ca, top, raw, mm = setup()
    rot = orbit(top)
    bonds = np.array([(a.index, b.index) for a, b in top.bonds()])
    ctx = mm.Context(
        raw,
        mm.VerletIntegrator(0.002),
        mm.Platform.getPlatformByName("CPU"),
        {"Threads": "1", "DeterministicForces": "true"},
    )

    def energy(x):
        ctx.setPositions(x)
        return ctx.getState(energy=True).getPotentialEnergy()._value

    setup_end = now()
    draws = []
    traces = []
    rows = []
    for k, x in enumerate(xs):
        t = now()
        i, trace, n = draw(lambda j: energy(rotate(x, rot, j * 2 * np.pi / N)), SEED + 1000 + k)
        draws.append(rotate(x, rot, i * 2 * np.pi / N))
        traces.append(trace)
        rows.append(
            dict(
                id="A" if k == 0 else f"generate-{(k - 1) // 4}-{(k - 1) % 4}",
                angle_bin=i,
                energies=n,
                accepted=int(trace[:, -1].sum()),
                online_s=now() - t,
            )
        )
    np.savez_compressed(
        out / "online.npz",
        draws=draws,
        traces=traces,
        bonds=bonds,
        ca=ca,
        moving=rot[2],
        axis=rot[:2],
    )
    online_end = now()
    table = []
    for k, x in enumerate(xs):
        e = np.array([energy(rotate(x, rot, j * 2 * np.pi / (2 * N))) for j in range(2 * N)])
        table.append(e)
        rows[k].update(evaluate(e, k))
    np.savez_compressed(out / "audit.npz", energy=table)
    with (out / "per_start.csv").open("w") as f:
        writer = csv.DictWriter(f, rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    stats = dict(
        openmm=mm.__version__,
        numpy=np.__version__,
        platform="CPU 1 thread",
        setup_s=setup_end - start,
        online_s=online_end - setup_end,
        audit_s=now() - online_end,
        source_sha256={p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in FILES},
    )
    (out / "costs.json").write_text(json.dumps(stats, indent=2) + "\n")
    print(stats)


if __name__ == "__main__":
    run(Path(sys.argv[1]) if len(sys.argv) > 1 else HERE / "results")
