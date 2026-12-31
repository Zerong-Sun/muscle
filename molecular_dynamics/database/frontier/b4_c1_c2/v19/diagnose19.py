"""Post-hoc geometry of raw transitions. Do not reuse as selection feedback."""

import csv
import sys
from pathlib import Path

import numpy as np
import transport19 as m

sys.path.insert(0, str(m.V18.parent))
from backbone18 import Chain  # noqa: E402


def report():
    c = Chain()
    with np.load(m.HERE / "results/data.npz") as data:
        a, owner, xs = data["anchors"], data["owner"], data["inputs"]
    R, D = m.maps(a[0], a[1:], owner)
    paths = list(csv.DictReader((m.HERE / "results/proposals.csv").read_text().splitlines()))
    rows = []
    for r in paths:
        if float(r["scale"]) != 1 or int(r["source"]) * int(r["target"]) != -1:
            continue
        t, k, sign = map(int, (r["frame"], r["channel"], r["direction"]))
        x = xs[t]
        y = m.transform(x, owner, R[1, k], D[k], 1.0, sign)
        hy = c.dist(y, c.heavybonds)
        change = abs(hy - c.dist(x, c.heavybonds))
        u = c.check(y)
        near = c.neighbors(y, 0.24)
        rows.append(
            dict(
                frame=t,
                arm=r["arm"],
                channel=k,
                sign=sign,
                log_accept=float(r["log_accept"]),
                delta_kj_mol=float(r["delta_kj_mol"]),
                max_heavy_change_nm=change.max(),
                heavy_outside=int(((hy < 0.095) | (hy > 0.19)).sum()),
                min_heavy_nm=c.dist(y, near).min() if len(near) else "",
                **u,
            )
        )
    return rows


if __name__ == "__main__":
    rows = report()
    with Path(sys.argv[1]).open("x") as f:
        w = csv.DictWriter(f, rows[0], lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
