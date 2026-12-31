"""Post hoc stability to reference replication and continuous distance residuals."""

import csv
import json
import sys
from pathlib import Path

import numpy as np
import score28 as s


def readout(root):
    shots = json.loads((root / "timing.json").read_text())["shots"]
    with np.load(root / "shots.npz") as f:
        y = f["paths"][:, -10:]
    pairs, _ = s.audit23.axis()
    with np.load(s.model.REF) as f:
        ref = f["refs"][2:].astype(float)
    labels = s.model.states(ref)
    i, j = pairs.T

    def dist(x):
        return np.linalg.norm(x[..., i, :] - x[..., j, :], axis=-1)

    opened = [dist(r[flags == 1]) for flags, r in zip(labels, ref, strict=True)]
    if not all(len(x) > 0 for x in opened):
        raise ValueError("no open control")
    rows = []
    for k in range(3):
        one = s.rep.learn_axis(ref[k : k + 1], pairs)
        other = s.rep.learn_axis(np.delete(ref, k, axis=0), pairs)
        single = s.rep.score(y, pairs, one)
        rest = s.rep.score(y, pairs, other)
        target = np.mean([a.mean(0) for m, a in enumerate(opened) if m != k], axis=0)

        def rms(d, anchor=target):
            return np.sqrt(np.mean((d - anchor) ** 2, axis=-1))

        cal = rms(opened[k])
        cut = np.quantile(cal, 0.95)
        err = rms(dist(y))
        for t, shot in enumerate(shots):
            rows.append(
                dict(
                    id=shot["id"],
                    rep=shot["rep"],
                    arm=shot["arm"],
                    reference=k + 2,
                    reference_open_n=len(cal),
                    single_min=single[t].min(),
                    others_min=rest[t].min(),
                    single_pass=int(single[t].min() >= 0.5),
                    others_pass=int(rest[t].min() >= 0.5),
                    reference_p95_nm=cut,
                    trial_median_nm=np.median(err[t]),
                    trial_max_nm=err[t].max(),
                    within=sum(err[t] <= cut),
                )
            )
    return rows


if __name__ == "__main__":
    root = Path(sys.argv[1])
    rows = readout(root)
    with (root / "sensitivity.csv").open("x") as f:
        w = csv.DictWriter(f, rows[0], lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
