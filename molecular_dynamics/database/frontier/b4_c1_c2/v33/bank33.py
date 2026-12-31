"""Exact finite-support test. The sidechain grid is deliberately enumerable."""

import hashlib
import json
import sys
from pathlib import Path
from time import perf_counter as now

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent / v) for v in ("v15", "v30", "v31")]
import field30 as f  # noqa: E402
from run15 import rotate  # noqa: E402

B, K, BURN, KEEP = 8, 48, 256, 2048
FINE = np.arange(B * K)
PILOT = FINE[::4]
SEED = 2026123133


def rotor(top, pairs):
    graph = [set() for _ in top.atoms()]
    for a, b in top.bonds():
        graph[a.index].add(b.index)
        graph[b.index].add(a.index)
    for res in sorted(top.residues(), key=lambda s: (abs(pairs + 1 - s.index).min(), s.index)):
        at = {a.name: a.index for a in res.atoms()}
        if not {"CA", "CB"} <= at.keys() or not any(
            a.element.symbol != "H" and a.name not in ("N", "C", "CA", "CB", "O", "OXT")
            for a in res.atoms()
        ):
            continue
        b, g = at["CA"], at["CB"]
        move = {g}
        todo = [g]
        while todo:
            i = todo.pop()
            for j in graph[i] - move:
                if i == g and j == b:
                    continue
                move.add(j)
                todo.append(j)
        if b not in move and move <= set(at.values()):
            return [res.index, res.name], (b, g, np.array(sorted(move - {g})))
    raise ValueError("no free rotor")


def norm(logp):
    a = np.exp(logp - logp.max())
    return a / a.sum()


def guide(energy):
    pilot = -energy[PILOT].reshape(B, -1) / f.RT
    assert np.isfinite(pilot).all()
    logz = np.logaddexp.reduce(pilot, axis=1) - np.log(K // 4)
    mass = np.zeros((B, K))
    mass[:, ::4] = np.array([norm(v) for v in pilot])
    q = (0.2 / K + 0.8 * sum(np.roll(mass, i, axis=1) for i in range(-2, 3)) / 5) / B
    return np.repeat(logz, K), q.ravel()


def draws(name, q):
    rng = np.random.default_rng([SEED, f.DOMAINS.index(name)])
    proposed = rng.choice(B * K, size=(BURN + KEEP, B), p=q)
    return proposed, np.log(rng.random(proposed.shape))


def sample(logp, q, proposed, logu):
    h = logp - np.log(q)
    state = np.arange(B) * K
    path = [state]
    accepted = []
    for y, u in zip(proposed, logu, strict=True):
        ok = u < h[y] - h[state]
        state = np.where(ok, y, state)
        path.append(state)
        accepted.append(ok)
    return np.array(path[BURN:]), np.array(accepted[BURN:])


def launch(name, out):
    import worker31 as w

    start = now()
    out = out / name
    out.mkdir(parents=True, exist_ok=False)
    base = f.ROOT / "v31/results" / name
    info = json.loads((base / "minimized.json").read_text())
    assert f.sha(base / "minimized.npz") == info["sha256"]
    _, ca, pairs = f.geometry(name)
    with np.load(base / "minimized.npz") as z:
        np.testing.assert_array_equal(z["ids"], np.arange(B))
        x = z["starts"]
    states = f.label(f.distances(x[:, ca], pairs))
    top, _ = w.load_domain(w.r.RAW, name)
    tag, rot = rotor(top, pairs)
    bonds = np.array([[a.index, b.index] for a, b in top.bonds()])
    lengths = f.distances(x, bonds)
    raw = w.system(name, pairs + 1, ca)
    mm = w.mm
    digest = hashlib.sha256(mm.XmlSerializer.serialize(raw).encode()).hexdigest()
    assert digest == info["system_sha256"]
    ctx = mm.Context(raw, mm.VerletIntegrator(0.001), w.PLATFORM, dict(w.PROPS, Threads="1"))
    energy = np.full(B * K, np.nan)
    err = np.zeros_like(energy)

    def fill(idx):
        for i in np.unique(idx):
            if np.isfinite(energy[i]):
                continue
            b, k = divmod(i, K)
            y = rotate(x[b], rot, 2 * np.pi * k / K)
            np.testing.assert_array_equal(y[ca], x[b, ca])
            err[i] = abs(f.distances(y, bonds) - lengths[b]).max()
            assert err[i] < 1e-10
            ctx.setPositions(y)
            energy[i] = ctx.getState(energy=True).getPotentialEnergy()._value
            assert np.isfinite(energy[i])

    setup = now() - start
    t = now()
    fill(PILOT)
    logz, q = guide(energy)
    y, u = draws(name, q)
    pilot = now() - t
    t = now()
    fill(y)
    n = int(np.isfinite(energy).sum())
    cost = now() - t
    data = {}
    clocks = {}
    for key, offset in [("direct", 0), ("expanded", logz)]:
        t = now()
        data[key], data[key + "_take"] = sample(-energy / f.RT - offset, q, y, u)
        clocks[key] = now() - t
    t = now()
    fill(FINE)
    audit = now() - t
    np.savez_compressed(
        out / "bank.npz",
        energy=energy,
        q=q,
        logz=logz,
        states=states,
        bonds=bonds,
        moving=rot[-1],
        axis=rot[:2],
        **data,
    )
    report = dict(
        system=digest,
        input=info["sha256"],
        rotor=tag,
        domain=name,
        bond_error_nm=float(err.max()),
        setup_s=setup,
        pilot_draw_s=pilot,
        cached_energy_s=cost,
        online_cells=n,
        sampling_s=clocks,
        audit_energy_s=audit,
        total_s=now() - start,
    )
    (out / "cost.json").write_text(json.dumps(report, indent=2) + "\n")
    print(name, tag, n, report["total_s"], flush=True)


if __name__ == "__main__":
    for name in f.DOMAINS:
        launch(name, Path(sys.argv[1]))
