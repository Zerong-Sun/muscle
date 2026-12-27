"""Can a whole 32-lane rotation use a far-field formula without shuffling?"""
import argparse
import csv
from pathlib import Path
import sys

import numpy as np

BASE = Path(__file__).resolve().parents[1] / "results/v2"
CUTS = (0.4, 0.5, 0.6, 0.7, 0.8)
RADIUS = 0.07  # half of the fixed-list skin, nm
GUARD = 0.00002


def distance2(delta, box):
    delta -= np.rint(delta/box)*box
    return (delta*delta).sum(axis=-1)


def scan():
    with np.load(BASE/"motion.npz") as f:
        x, y, box = f["X"], f["Y"], f["box"].astype(float)
        xyz, steps, seed = f["posq"][:, :, :3].astype(float), f["step"], int(f["seed"])
    with (BASE/"predict.csv").open() as f:
        ref = {int(r["step"]): int(r["hits"]) for r in csv.DictReader(f)
               if int(r["seed"]) == seed and int(r["start"]) == steps[0] and r["model"] == "fixed"}
    lane = np.arange(32)
    col = (lane[:, None]+lane[None, :]) % 32
    n = xyz.shape[1]
    counts = np.zeros((len(CUTS), 5), dtype=np.int64)
    hits = np.zeros(len(steps), dtype=np.int64)
    motion = distance2(xyz-xyz[0], box).max(axis=1)
    for start in range(0, len(x), 256):
        chunk = slice(start, start+256)
        i = x[chunk, None, None]*32 + lane
        j = y[chunk][:, col]
        valid = (i < n) & (j < n)
        for step, p in enumerate(xyz):
            s = distance2(p[np.minimum(i, n-1)]-p[np.minimum(j, n-1)], box)
            s[~valid] = np.inf
            mins = s.min(axis=-1)
            if step == 0:
                first = mins
            busy = mins < 1
            hits[step] += np.sum(s < 1)
            for row, cut in zip(counts, CUTS):
                near = mins < cut*cut
                certified = (first > (cut+2*RADIUS+GUARD)**2) & (motion[step] <= RADIUS**2)
                assert not np.any(near & certified)
                row += [np.sum((s >= cut*cut) & (s < 1)), busy.sum(), (busy & ~near).sum(),
                        (busy & certified).sum(), certified.sum()]
    assert list(hits) == [ref[int(t)] for t in steps]
    for cut, row in zip(CUTS, counts):
        yield [cut, len(x)*32*len(steps), hits.sum(), *row, f"{np.sqrt(motion.max()):.9g}"]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    rows = list(scan())
    def report(f):
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(["cut_nm", "rounds", "hits", "far_hits", "busy", "far_only_busy",
                         "certified_busy", "certified_all", "max_motion_nm"])
        writer.writerows(rows)
    report(sys.stdout)
    if args.out:
        with args.out.open("x") as f:
            report(f)


if __name__ == "__main__":
    main()
