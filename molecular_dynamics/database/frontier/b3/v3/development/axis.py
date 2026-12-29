"""Development overlap of collective expansion and internal end-state movement."""

# ruff: noqa: E402
import csv
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT), str(ROOT.parent / "v1")]
from model import Geometry, align, norm
from modes.generator import basis


def analyze():
    for folder in ("v1/panel", "v1/midrange", "v2/heldout"):
        for p in sorted((ROOT.parent / folder / "public").glob("*.npy")):
            a = np.load(p)
            b = align(np.load(ROOT.parent / folder / "sealed" / p.name), a)
            g = Geometry(a)
            modes, part = basis(g)
            m = modes[:, 3:-3].reshape(6, -1)
            x = a[3:-3] - a[3:-3].mean(0)
            d = (b - a)[3:-3]
            i, j = g.core[:, g.d0 < 0.90]
            v = a[i] - a[j]
            v /= norm(v)[:, None]
            strain = np.einsum("kij,ij->ki", modes[:, i] - modes[:, j], v)
            h = strain @ strain.T
            soft = np.linalg.inv(h + np.eye(6) * np.trace(h) * 0.01)
            grad = m @ x.ravel()
            top = np.linalg.eigh(soft)[1][:, -1]
            score = {}
            for name, y in [
                ("soft", top),
                ("rg", grad),
                ("flex", soft @ grad),
                ("load", soft @ strain.sum(1)),
                ("rad", np.sign(grad) * np.sqrt(part) * np.abs(grad) ** 0.5),
            ]:
                f = y @ m
                score[name] = abs(f @ d.ravel()) / np.linalg.norm(f) / np.linalg.norm(d)
            yield dict(case=p.stem, **score)


if __name__ == "__main__":
    rows = list(analyze())
    w = csv.DictWriter(sys.stdout, fieldnames=list(rows[0]))
    w.writeheader()
    w.writerows(rows)
