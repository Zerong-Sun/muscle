"""Run a fresh physical energy scan, then compute the full MH decision ledger."""

import csv
import json
import sys
from pathlib import Path
from time import perf_counter as now

import numpy as np
import torsion20 as m


def scan(out):
    import physical18 as md

    begin = now()
    out.mkdir(exist_ok=False)
    mm = md.mm
    data = m.source()
    _, xs, _, theta, *_ = data
    raw = md.prep()[-1]
    ctx = mm.Context(raw, mm.VerletIntegrator(0.002), md.PLAT, dict(md.PROPS, Threads="1"))

    def energy(x):
        ctx.setPositions(x)
        return ctx.getState(energy=True).getPotentialEnergy()._value

    e = np.empty((len(xs), 2, len(theta), 2))
    start = np.array([energy(x) for x in xs])
    np.testing.assert_allclose(start, data[-1], atol=1e-7, rtol=0)
    for idx, _, y, *_ in m.moves(data):
        e[idx] = energy(y)
    assert np.isfinite(e).all()
    np.savez_compressed(out / "potentials.npz", start=start, energy=e)
    (out / "cpu.json").write_text(
        json.dumps(
            dict(openmm=mm.__version__, numpy=np.__version__, cpu=1, scan_s=now() - begin), indent=2
        )
        + "\n"
    )


def evaluate(out):
    from backbone18 import Chain

    chain = Chain()
    data = m.source()
    ca, xs, anchors, theta, axes, bonds, depth, before = data
    with np.load(out / "potentials.npz") as f:
        e = f["energy"]
        np.testing.assert_allclose(before, f["start"], atol=1e-7, rtol=0)
    rows = []
    after = xs.copy()
    for idx, x, y, delta, q, r, pick, u in m.moves(data):
        t, si, k, di = idx
        source = m.prev.state(x, ca)
        target = m.prev.state(y, ca)
        inv = m.turn(y, axes, depth, -delta)
        back = np.max(abs(inv - x))
        err = np.max(abs(chain.dist(y, bonds) - chain.dist(x, bonds)))
        alpha = m.prev.ratio(before[t], e[idx], q, r)
        beta = m.prev.ratio(e[idx], before[t], r, q)
        lf = -before[t] / m.prev.RT + np.log(q) + alpha
        lr = -e[idx] / m.prev.RT + np.log(r) + beta
        acc = bool(pick and np.log(u) < alpha)
        if acc:
            after[t] = y
        checks = (
            chain.check(y)
            if source * target == -1
            else dict.fromkeys(["min_nm", "max_nm", "flips", "clashes", "ok"], "")
        )
        rows.append(
            dict(
                frame=t,
                arm="direct" if t < 16 else "deep" if t < 32 else "anchor",
                scale=m.prev.SCALES[si],
                channel=k,
                sign=1 - 2 * di,
                source=source,
                target=target,
                forward=q,
                reverse=r,
                delta=e[idx] - before[t],
                log_accept=alpha,
                flow_error=abs(lf - lr) / max(abs(lf), abs(lr), 1),
                back_nm=back,
                bond_nm=err,
                pick=int(pick),
                accept=int(acc),
                **checks,
            )
        )
    return rows, after


def save(out):
    begin = now()
    rows, after = evaluate(out)
    with (out / "audit.csv").open("x") as fh:
        w = csv.DictWriter(fh, rows[0], lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    np.savez_compressed(out / "draws.npz", after=after)
    (out / "audit.json").write_text(
        json.dumps(dict(numpy=np.__version__, audit_s=now() - begin), indent=2) + "\n"
    )


if __name__ == "__main__":
    if sys.argv[1] == "scan":
        scan(Path(sys.argv[2]))
    elif sys.argv[1] == "audit":
        save(Path(sys.argv[2]))
    else:
        raise ValueError(sys.argv[1])
