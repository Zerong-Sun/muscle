"""Analyze development displacement in the old generator basis."""

# ruff: noqa: E402
import csv
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT.parent / "v1"), str(ROOT.parent / "v3")]
from model import Geometry, align, norm
from selective.generator import proposals


def extract(g):
    out = {}

    def inspect(frame, event, arg):
        if event == "return" and frame.f_code is proposals.__code__:
            out.update(frame.f_locals)

    sys.setprofile(inspect)
    try:
        proposals(g, np.random.default_rng(0))
    finally:
        sys.setprofile(None)
    return out


def analyze(g, b):
    a = g.a
    d = (align(b, a) - a)[3:-3].ravel()
    rms = np.linalg.norm(d) / np.sqrt(len(a) - 6)
    d = d / np.linalg.norm(d)
    info = extract(g)
    m = info["basis"]
    vals, u = np.linalg.eigh(m @ m.T)
    modes = (u.T @ m)[::-1]
    radial = info["response"]
    soft = modes[0]
    r = radial / np.linalg.norm(radial)
    top = soft / np.linalg.norm(soft)
    x = (a[3:-3] - a[3:-3].mean(0)).ravel()
    xyz = g.modes[:, 3:-3].reshape(6, -1)
    q = np.linalg.qr(xyz.T)[0]
    anm = q @ (q.T @ x)

    def change(t):
        field = t.reshape(-1, 3) * (0.217 * np.sqrt(len(a) - 6))
        i, j = g.core - 3
        ii = g.d0 < 1.6
        y = x.reshape(-1, 3) + field
        after = norm(y[i[ii]] - y[j[ii]])
        before = g.d0[ii]
        return (
            int(((before < 0.77) & (after > 0.93)).sum()),
            int(((before > 0.83) & (after < 0.67)).sum()),
            float((np.abs(after[before < 0.9] - before[before < 0.9]) > 0.1).mean()),
        )

    row = dict(
        n=len(a),
        rms=rms,
        fraction=info["fraction"],
        power=vals[-1] / vals.sum(),
        ratio=vals[-1] / vals[-2],
        size=info["size"],
        r_top=abs(top @ r),
        radial=-r @ d,
        top=abs(top @ d),
        anm=abs(anm @ d) / np.linalg.norm(anm),
        best6=np.linalg.norm(q.T @ d),
        top3=np.linalg.norm(modes[:3] @ d / np.linalg.norm(modes[:3], axis=1)),
        soft=vals[-1],
    )
    for sign, name in [(-1, "in"), (1, "out")]:
        row[name + "loss"], row[name + "add"], row[name + "strain"] = change(sign * r)
    return row


def run():
    for p in [
        "v3/domains",
        "v2/heldout",
        "v1/panel",
        "v1/midrange",
        "v3/experimental",
        "v3/trajectory",
    ]:
        for fp in sorted((ROOT.parent / p / "public").glob("*.npy")):
            yield dict(
                case=fp.stem,
                **analyze(Geometry(np.load(fp)), np.load(fp.parent.parent / "sealed" / fp.name)),
            )


if __name__ == "__main__":
    rows = list(run())
    w = csv.DictWriter(sys.stdout, list(rows[0]))
    w.writeheader()
    w.writerows(rows)
