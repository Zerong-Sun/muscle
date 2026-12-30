"""Development diagnostic only: how much motion is outside A's low modes?"""

import csv
import sys
from pathlib import Path

import numpy as np

BASE = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(BASE / "v1"))
from model import Geometry, align, norm, rms  # noqa: E402


def movements():
    for group in ("v1/panel", "v1/midrange", "v2/heldout"):
        for f in sorted((BASE / group / "public").glob("*.npy")):
            a = np.load(f)
            b = align(np.load(BASE / group / "sealed" / f.name), a)
            g = Geometry(a)
            d = (b - a)[3:-3].ravel()
            d /= np.linalg.norm(d)
            u = np.array([(align(a + mode * 0.001, a) - a)[3:-3].ravel() for mode in g.modes])
            q = np.linalg.qr(u.T)[0]
            c = q.T @ d
            yield dict(
                case=f.stem,
                n=len(a),
                rmsd_nm=rms(b, a),
                motion_peak=norm((b - a)[3:-3]).max(),
                mode1=abs(c[0]),
                max_single=abs(c).max(),
                mode6=np.linalg.norm(c),
                dominant=np.argmax(abs(c)) + 1,
            )


if __name__ == "__main__":
    data = list(movements())
    w = csv.DictWriter(sys.stdout, fieldnames=list(data[0]))
    w.writeheader()
    w.writerows(data)
