"""Replay one fixed ordinary-pair window. No OpenMM or GPU runtime required."""
import argparse
import csv
import io
import math
from pathlib import Path

import numpy as np

RESULTS = Path(__file__).resolve().parents[1] / "results"
ALPHA = 3.12341327434  # nm^-1, fixed in gpu/src/run.py


def records(name):
    with (RESULTS / name).open() as f:
        return list(csv.DictReader(f))


def radial(s):
    """K and dK/ds for the direct Ewald force q_i q_j C K(s) d."""
    r = np.sqrt(s)
    a = ALPHA
    erfc = np.fromiter(map(math.erfc, a*r), float, count=len(s))
    g = 2*a/math.sqrt(math.pi)*np.exp(-a*a*s)
    k = (erfc/r + g)/s
    return k, -(1.5*k + a*a*g)/s


def pairs(sample):
    # X is a block index. Y is already an atom index, including padding.
    # The tile layout stays fixed throughout this archived rebuild interval.
    n = sample["posq"].shape[1]
    x = sample["X"][:, None, None]*32 + np.arange(32, dtype=np.int32)[None, :, None]
    y = sample["Y"][:, None, :]
    tile, i, j = np.nonzero((x < n) & (y < n))
    return x[tile, i, 0], y[tile, 0, j].astype(np.int32)


def active(xyz, box, i, j):
    chunks = []
    for start in range(0, len(i), 250000):
        part = slice(start, start+250000)
        d = xyz[i[part]] - xyz[j[part]]
        d -= box*np.rint(d/box)
        chunks.append(np.flatnonzero(np.sum(d*d, axis=1) < 1.) + start)
    idx = np.concatenate(chunks)
    d = xyz[i[idx]] - xyz[j[idx]]
    d -= box*np.rint(d/box)
    s = np.sum(d*d, axis=1)
    assert np.all((s > 0) & (s < 1))
    return idx, d, s, *radial(s)


def compare(prev, curr, charge, i, j):
    idx, d, s, k, _ = curr
    last, d0, s0, k0, derivative = prev
    # Both are sorted arrays of unique slot indices, so no hash or sort.
    old = np.zeros(len(i), dtype=bool)
    old[last] = True
    b = old[idx]
    old[last] = False
    old[idx] = True
    a = old[last]
    shared = idx[b]
    assert np.array_equal(last[a], shared)
    v, v0 = d[b], d0[a]
    ds = s[b]-s0[a]
    sin2 = np.sum(np.cross(v0, v)**2, axis=1)/(s0[a]*s[b])
    q2 = (charge[i[shared]]*charge[j[shared]])**2
    exact = v*k[b, None]
    norm2 = np.sum(q2*np.sum(exact**2, axis=1))

    def error2(est):
        return np.sum(q2*np.sum((est-exact)**2, axis=1))

    taylor = k0[a]+derivative[a]*ds
    return dict(before=len(last), after=len(idx), kept=len(shared),
                entered=len(idx)-len(shared), left=len(last)-len(shared),
                angle_gt_1pct=int(np.sum(sin2 > 1e-4)),
                ds_rel_gt_1pct=int(np.sum(np.abs(ds) > 0.01*s0[a])),
                norm2=norm2, old2=error2(v0*k0[a, None]),
                radial2=error2(v*k0[a, None]), linear2=error2(v*taylor[:, None]))


def transitions():
    with np.load(RESULTS/"v2/motion.npz") as f:
        steps, posq, box = f["step"], f["posq"].astype(float), f["box"].astype(float)
        assert np.all(np.diff(steps) == 1) and np.all(posq[:, :, 3] == posq[0, :, 3])
        expected = {int(r["step"]): int(r["hits"]) for r in records("v2/predict.csv")
                    if int(r["seed"]) == int(f["seed"]) and int(r["start"]) == steps[0]
                    and r["model"] == "fixed"}
        i, j = pairs(f)
    previous = None
    rows = []
    for step, p in zip(steps, posq):
        current = active(p[:, :3], box, i, j)
        assert len(current[0]) == expected[step]
        if previous is not None:
            rows.append(dict(step=step, **compare(previous, current, p[:, 3], i, j)))
        previous = current
    rows.append(dict(step="total", **{k: sum(r[k] for r in rows) for k in rows[0] if k != "step"}))
    for row in rows:
        for k in ("old", "radial", "linear"):
            row[k+"_rel_rms"] = f'{math.sqrt(row[k+"2"]/row["norm2"]):.9g}'
        for key in ("norm2", "old2", "radial2", "linear2"):
            row[key] = f'{row[key]:.10g}'
    return rows


def budget():
    baseline = {r["version"]: r for r in records("v4/work.csv")}
    ref = int(baseline["V2"]["executed"])
    for version, filename in (("tierfuse", "medium_coverage"), ("tierfusel", "tier_coverage")):
        rows = [r for r in records("v4/"+filename+".csv") if r["frame"] != "1"]
        assert len(rows) == int(baseline[version]["samples"])
        def total(key):
            return sum(int(r[key]) for r in rows)
        early = total("tiles")-total("late_tiles")
        late = total("late_tiles")-total("skipped_tiles")
        assert early+late == int(baseline[version]["executed"]) and not total("skipped_hits")
        yield dict(version=version, samples=len(rows), v2=ref, early=early, executed_late=late,
                   late_hits=total("late_hits"), optimistic_saved=ref-early,
                   optimistic_pct=f'{100*(ref-early)/ref:.6f}')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, help="create new CSV files without overwriting")
    args = parser.parse_args()
    for name, rows in (("blocks", list(budget())), ("pairs", transitions())):
        f = io.StringIO()
        writer = csv.DictWriter(f, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
        print(f.getvalue(), end="")
        if args.out:
            args.out.mkdir(parents=True, exist_ok=True)
            with (args.out/(name+".csv")).open("x") as dest:
                dest.write(f.getvalue())


if __name__ == "__main__":
    main()
