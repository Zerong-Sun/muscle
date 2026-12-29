"""Generate and freeze full atoms without loading reference ensembles."""

import csv
import sys
from pathlib import Path
from time import perf_counter as now
from time import process_time

from common import DESIGN, HERE, INT, digest, runs, stamp

# isort: split
import crossing
import numpy as np
import torsions as tor
from closure import Chain
from shortlist import changes, gaps_from_local, policies, representatives
from system_md import load_domain


def chain_data(top, x, ca):
    p, check, heavy, axes, groups = tor.graph(top, omit_ss=True)
    assert not groups and np.array_equal(p, np.arange(len(x))) and np.array_equal(ca, check)
    bridges = []
    for a, b in top.bonds():
        if a.name == b.name == "SG":

            def cb(s):
                return next(t.index for t in s.residue.atoms() if t.name == "CB")

            bridges.append([cb(a), a.index, b.index, cb(b)])
    return Chain(x, axes, np.array(bridges, int).reshape(-1, 4)), axes, heavy


def replay(top, x, seed, chain):
    result = {}

    def build(x, ca, axes, n, seed, p):
        coords, info = [], []
        for th, pairs in crossing.motions(chain, ca, np.random.default_rng(seed), n):
            y, _, err, shrink, it = chain.solve(th, ca)
            coords.append(y)
            info.append(
                dict(
                    method="crossing",
                    family="crossing",
                    closure_nm=err,
                    shrinks=shrink,
                    fallback=it < 0,
                    targets=len(pairs),
                )
            )
        result.update(xyz=np.stack(coords), info=info)
        return result["xyz"], info

    def capture(z, r, bad, worst, initial):
        result.update(bad=bad, worst=worst, initial=initial)
        return initial, np.full(8, 1 / 8)

    tor._propose(top, x, 64, 8, seed, builder=build, selector=capture)
    return result


def freeze(folder, domain, seed, pool):
    start, cpu = now(), process_time()
    folder.mkdir(parents=True)
    with np.load(HERE / "inputs" / (domain + ".npz")) as a:
        x, ca = a["x0"], a["ca"]
    top, _ = load_domain(INT / "data", domain)
    chain, axes, heavy = chain_data(top, x, ca)
    setup = now()
    if pool == "cross":
        data = replay(top, x, seed, chain)
    else:
        from collective_b2 import generate

        data = generate(top, chain, axes, ca, heavy, seed)
    xyz, info = data["xyz"], data["info"]
    z = xyz[:, ca]
    assert xyz.shape == (64, *x.shape) and np.isfinite(xyz).all()
    bonds = np.array([[a.index, b.index] for a, b in top.bonds()]).T

    def lengths(y):
        return tor.norm(y[..., bonds[0], :] - y[..., bonds[1], :])

    bond_err = abs(lengths(xyz) - lengths(x)).max(1)
    valid = []
    for i, row in enumerate(info):
        reason = row.pop("reason", "")
        if row["fallback"]:
            reason = "closure"
        elif bond_err[i] > 1.0e-7:
            reason = "bond"
        elif data["worst"][i] > DESIGN["max_heavy_compression_nm"]:
            reason = "clash"
        valid.append(not reason)
        row.update(
            id=i,
            eligible=not reason,
            rejection_reason=reason,
            max_bond_error_nm=float(bond_err[i]),
            compression_nm=float(data["worst"][i]),
            clash_score=float(data["bad"][i]),
            max_atom_nm=float(tor.norm(xyz[i] - x).max()),
            max_interior_ca_nm=float(tor.norm(z[i, 3:-3] - x[ca[3:-3]]).max()),
        )
    valid = np.array(valid)
    built = now()
    i, j = np.triu_indices(len(ca), 4)
    rep = representatives(z, tor.norm(z[:, i] - z[:, j]), data["bad"], valid, data.get("initial"))
    ranked = now()
    if pool == "cross":
        with (INT / "results/transfer.csv").open() as f:
            pairs = np.array(
                [
                    (int(r["i"]) - 1, int(r["j"]) - 1)
                    for r in csv.DictReader(f)
                    if r["target"] == "long" and r["domain"] == domain
                ]
            ).T
        change = changes(z, x[ca], pairs)
    else:
        local = [r["id"] for r in info if r["method"] == "local"]
        assert local
        pairs = gaps_from_local(z, x[ca], local)
        change = changes(z, x[ca], pairs, DESIGN["margin_nm"])
    gap = now()
    choices, costs = policies(rep, change, valid)
    write = now()
    np.savez_compressed(folder / "pool.npz", xyz=xyz, ca_xyz=z, ca=ca, gaps=pairs)
    stamp(dict(info=info, selected=choices), folder / "picks.json")
    stamp({f: digest(folder / f) for f in ("pool.npz", "picks.json")}, folder / "frozen.json")
    stamp(
        dict(
            domain=domain,
            seed=seed,
            pool=pool,
            setup_s=setup - start,
            build_screen_s=built - setup,
            rank_s=ranked - built,
            gap_s=gap - ranked,
            choose_s=costs,
            write_s=now() - write,
            total_s=now() - start,
            cpu_s=process_time() - cpu,
        ),
        folder / "generation.json",
    )
    print(
        folder.name,
        "eligible",
        valid.sum(),
        "gaps",
        len(pairs.T),
        "seconds",
        round(now() - start, 3),
        flush=True,
    )


if __name__ == "__main__":
    out = Path(sys.argv[1])
    pool = sys.argv[2]
    assert pool in DESIGN["pools"]
    for folder, args in runs(out, [pool]):
        freeze(folder, **args)
    stamp(
        {
            str(d.relative_to(out) / "frozen.json"): digest(d / "frozen.json")
            for d, _ in runs(out, [pool])
        },
        out / (pool + ".lock.json"),
    )
