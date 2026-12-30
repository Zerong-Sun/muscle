"""Independent distances, energies and nonbonded overlaps on frozen production coordinates."""

import sys
from pathlib import Path

import numpy as np
import openmm as mm
from check import PROD, SCORES, A, D, Model, chi, decode, key, read, write


def minima(xyz, i, j):
    values = np.empty(len(xyz))
    for offset in range(0, len(xyz), 16):
        x = xyz[offset : offset + 16]
        d = x[:, i] - x[:, j]
        values[offset : offset + len(x)] = np.sqrt(np.einsum("ijk,ijk->ij", d, d).min(axis=1))
    return values


def probe(m, tag, x, pairs):
    x = x.reshape((-1, 582, 3)).astype(float)
    uid, gaps = pairs
    i, j = uid
    all_gap = minima(x, i, j)
    i, j = gaps
    heavy_gap = minima(x, i, j)
    ca = x[:, m.ca[3:-3]]
    shift = np.linalg.norm(np.diff(ca, axis=0), axis=-1).max(axis=1)
    return dict(
        trial=tag,
        frames=len(x),
        all_min_nm=all_gap.min(),
        heavy_min_nm=heavy_gap.min(),
        all_under_010=int((all_gap < 0.10).sum()),
        heavy_under_020=int((heavy_gap < 0.20).sum()),
        max_internal_shift_min_nm=shift.min(),
    )


def pairs(m):
    sysobj = m.ctx.getSystem()
    nb = next(f for f in sysobj.getForces() if isinstance(f, mm.NonbondedForce))
    keep = np.triu(np.ones((582, 582), dtype=bool), 1)
    for k in range(nb.getNumExceptions()):
        i, j, *_ = nb.getExceptionParameters(k)
        keep[min(i, j), max(i, j)] = False
    i, j = np.where(keep)
    heavy = m.heavy[i] & m.heavy[j]
    return (i, j), (i[heavy], j[heavy])


def proposal_check(m, path, seed, trace):
    pool = read(path / "pool.csv")
    ledger = read(path / "segments.csv")
    ih = 0
    idist = 0
    raw_selected = []
    max_de = 0
    for r in range(3):
        rng = np.random.default_rng([seed, r])
        for s in range(64):
            rec = pool[64 * r + s]
            k = int(rng.integers(len(m.sites)))
            site = m.sites[k]
            center = int(rng.choice([v for v in (-60, 60, 180) if v != m.initial[k]]))
            assert key(rec) == (site, center)
            target = center + rng.uniform(-14, 14)
            # Rotate by decomposing the displacement in a local orthonormal basis.
            N, ca, cb, cg = m.idx[k]
            o = m.x[ca]
            u = m.x[cb] - o
            u = u / np.linalg.norm(u)
            v = np.cross(u, m.x[cg] - o)
            v /= np.linalg.norm(v)
            w = np.cross(u, v)
            delta = np.deg2rad(target - m.base[k])
            x = m.x.copy()
            moved = m.move[k]
            y = x[moved] - o
            v2 = np.cos(delta) * v + np.sin(delta) * w
            w2 = np.cos(delta) * w - np.sin(delta) * v
            x[moved] = o + np.column_stack((y @ u, y @ v, y @ w)) @ np.stack([u, v2, w2])
            actual = chi(x[m.idx[k]])
            assert abs((actual - target + 180) % 360 - 180) < 1e-10
            others = np.flatnonzero(m.res != site)
            gap = np.linalg.norm(x[moved, None] - x[others], axis=-1)
            all_gap = gap.min()
            heavy_gap = gap[m.heavy[moved]][:, m.heavy[others]].min()
            assert abs(all_gap - float(rec["any_nm"])) < 1e-12
            assert abs(heavy_gap - float(rec["heavy_nm"])) < 1e-12
            passed = all_gap >= 0.148 and heavy_gap >= 0.27
            if passed:
                m.ctx.setPositions(x)
                de = m.get()[2] - m.base_energy
                max_de = max(max_de, abs(de - float(rec["delta_kjmol"])))
                passed = de <= 120.0
                ih += int(not passed)
            else:
                assert rec["delta_kjmol"] == ""
                idist += 1
            assert int(rec["legal"]) == passed
            if int(rec["selected"]):
                assert passed
                (slot,) = [
                    int(z["segment"])
                    for z in ledger
                    if int(z["round"]) == r + 1 and (site, center) in decode(z["injected"])
                ]
                assert np.allclose(trace[slot], x, atol=1e-12, rtol=0)
                raw_selected.append(x)
    return dict(
        trial=path.name,
        raw=len(pool),
        distance_rejected=idist,
        energy_rejected=ih,
        selected=len(raw_selected),
        max_delta_abs_kj_mol=max_de,
    ), raw_selected


def main(out):
    m = Model(A, 881931)
    check = pairs(m)
    pools = []
    geometry = []
    selected = []
    for trial in read(SCORES / "discoveries.csv"):
        label = trial["trial"]
        path = PROD / label
        with np.load(path / "trace.npz") as z:
            if (path / "pool.csv").exists():
                pool, positions = proposal_check(m, path, int(trial["seed"]), z["initial"])
                pools.append(pool)
                selected.extend(positions)
            geometry.append(probe(m, label, z["frames"], check))
    write(out / "pools.csv", pools)
    for name in ("extended", "returns"):
        frames = []
        for r in read(D / name / "costs.csv"):
            with np.load(D / name / r["filename"]) as z:
                frames.append(z["frames"])
        geometry.append(probe(m, name, np.array(frames), check))
    geometry.append(probe(m, "selected_proposals", np.array(selected), check))
    write(out / "geometry.csv", geometry)


if __name__ == "__main__":
    main(Path(sys.argv[1]))
