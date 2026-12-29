"""Recover signed rotations and retry only clashing collective proposals, without targets."""

import sys
from pathlib import Path
from time import perf_counter as now
from time import process_time

import numpy as np
from setup_b2 import DESIGN, HERE, INPUT, INT, V1, P, combinations, digest, read, stamp

# isort: split
from collective_b2 import close, compressions, indices, orientation, rotate_side, swept
from freeze import chain_data
from shortlist import changes, policies, representatives
from system_md import load_domain
from torsions import align, norm


def angle(y, ix):
    a, b, c, d = y[ix]
    u = c - b
    u /= norm(u)[:, None]
    v, w = a - b, d - c
    v -= u * (u * v).sum(1)[:, None]
    w -= u * (u * w).sum(1)[:, None]
    return np.arctan2((np.cross(u, v) * w).sum(1), (v * w).sum(1))


def pivots(top, axes, side):
    res = [{a.name: a.index for a in r.atoms()} for r in top.residues()]
    res = [r for r in res if "CA" in r]
    rows = []
    for k, kind, a, b, _ in axes:
        ends = (res[k - 1]["C"], res[k]["C"]) if kind == "phi" else (res[k]["N"], res[k + 1]["N"])
        rows.append([ends[0], a, b, ends[1]])
    nitrogen = {r["CA"]: r["N"] for r in res}
    rows.extend([nitrogen[a], a, b, idx[0]] for a, b, idx in side)
    return np.array(rows).T


def decorate(proposal, side, chi, fraction):
    for j in np.flatnonzero(abs(chi) > 1.0e-9):
        rotate_side(proposal, side[j], chi[j] * fraction)
    return proposal


def recover(top, chain, axes, ca, heavy, y, info):
    x = chain.x
    bb, chiral, side = indices(top)
    ix = pivots(top, axes, side)
    zero = angle(x, ix)
    stereo = orientation(x, chiral)
    check = compressions(x, heavy)
    a, b = np.array([[i.index, j.index] for i, j in top.bonds()]).T
    bonds = norm(x[a] - x[b])
    z = y.copy()
    trace = []
    for i, r in enumerate(info):
        if r["method"] not in P["shrink_only"] or r["rejection_reason"] != "clash":
            continue
        theta = (angle(y[i], ix) - zero + np.pi) % (2 * np.pi) - np.pi
        th, chi = theta[: len(axes)], theta[len(axes) :]
        original = decorate(align(chain.coords(th), x, ca), side, chi, 1.0)
        err = float(norm(original - y[i]).max())
        if err > 1.0e-7:
            raise ValueError(f"Unreproducible direction {i}: {err}")
        for fraction in P["amplitudes"]:
            candidate, residual, s = close(chain, fraction * th, ca)
            decorate(candidate, side, chi, fraction)
            cost, peak = check(candidate)
            length = float(abs(norm(candidate[a] - candidate[b]) - bonds).max())
            gap = swept(x[bb], candidate[bb])
            reason = ""
            if s or residual >= 2.0e-9:
                reason = "closure"
            elif length > 1.0e-7:
                reason = "bond"
            elif gap < 0.19 or norm(np.diff(candidate[bb], axis=0)).max() > 0.18:
                reason = "backbone_screen"
            elif (stereo * orientation(candidate, chiral) <= 0).any():
                reason = "chirality"
            elif peak > DESIGN["max_heavy_compression_nm"]:
                reason = "clash"
            trace.append(
                dict(
                    id=i,
                    fraction=fraction,
                    reason=reason,
                    reconstruction_nm=err,
                    max_bond_nm=length,
                    swept_nm=gap,
                    compression_nm=peak,
                    closure_nm=residual,
                )
            )
            if not reason:
                z[i] = candidate
                r.update(fraction=fraction, eligible=True, rejection_reason="", clash_score=cost)
                break
    return z, trace


def freeze(dest, n, seed):
    folder = dest / f"{n}_{seed}"
    folder.mkdir(parents=True)
    src = INPUT / f"{n}_{seed}_mixed"
    for f, h in read(src / "frozen.json").items():
        assert digest(src / f) == h
    with np.load(src / "pool.npz") as npz:
        raw, ca, gaps = npz["xyz"], npz["ca"], npz["gaps"]
    with np.load(V1 / "inputs" / f"{n}.npz") as npz:
        x = npz["x0"]
        np.testing.assert_array_equal(ca, npz["ca"])
    old = read(src / "picks.json")
    cost = read(src / "generation.json")
    result = {}
    for arm in P["arms"]:
        info = [dict(r, fraction=1.0) for r in old["info"]]
        y = raw
        trials = []
        t, c = now(), process_time()
        if arm == "scaled":
            top, _ = load_domain(INT / "data", n)
            chain, axes, heavy = chain_data(top, x, ca)
            y, trials = recover(top, chain, axes, ca, heavy, raw, info)
        elapsed = now() - t
        t = now()
        valid = np.array([r["eligible"] for r in info])
        z = y[:, ca]
        i, j = np.triu_indices(len(ca), 4)
        medoids = representatives(
            z, norm(z[:, i] - z[:, j]), np.array([r["clash_score"] for r in info]), valid
        )
        selected, times = policies(medoids, changes(z, x[ca], gaps, DESIGN["margin_nm"]), valid)
        if arm == "fixed":
            assert selected == old["selected"]
        rank = now() - t
        result[arm] = dict(
            valid=int(valid.sum()),
            refit_s=elapsed,
            selection_s=rank,
            source_s=cost["setup_s"] + cost["build_screen_s"] + cost["write_s"] + cost["gap_s"],
            choose_s=times,
            core_s=process_time() - c,
        )
        changed = [r["id"] for r in info if r["fraction"] < 1.0]
        if arm == "scaled":
            t = now()
            np.savez_compressed(folder / "updated.npz", ids=changed, xyz=y[changed])
            result[arm]["write_s"] = now() - t
        stamp(dict(selected=selected, updated=changed, trials=trials), folder / f"{arm}.json")
    stamp(result, folder / "timing.json")
    print(folder.name, result["fixed"]["valid"], result["scaled"]["valid"], flush=True)


if __name__ == "__main__":
    out = Path(sys.argv[1])
    out.mkdir(parents=True)
    stamp(read(HERE / "protocol.json"), out / "protocol.json")
    for n, s in combinations():
        freeze(out, n, s)
    stamp(
        {str(f.relative_to(out)): digest(f) for f in sorted(out.rglob("*")) if f.is_file()},
        out / "frozen.json",
    )
