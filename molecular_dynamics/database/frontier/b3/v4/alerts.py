"""Inspect all control alerts in frozen v4 blind batches. No new launches."""

import csv
import sys
from pathlib import Path

from report import PANELS, batches, decode, group, read, rms


def rows():
    for split, p, m, folder in batches():
        if split == "development":
            continue
        records = [
            other_idx
            for other_idx in read(folder / "scores/validation.csv")
            if other_idx["status"] == "control_alert"
        ]
        rounds = group(read(folder / "rounds.csv"), "run")
        for (run,), items in group(records, "run").items():
            a, x, n, pool, _, _ = decode(folder, PANELS[p] / "public", rounds[(run,)])
            for t in items:
                i = int(t["node"])
                for j in map(int, t["other_nodes"].split()):
                    left, right = n[i]["root"], n[j]["root"]
                    first_idx, other_idx = n[left]["proposal"], n[right]["proposal"]
                    first = a if first_idx < 0 else pool[first_idx].astype(float)
                    other = a if other_idx < 0 else pool[other_idx].astype(float)
                    separation = rms(other, first)
                    center = x[i, -1]
                    yield dict(
                        panel=p,
                        method=m,
                        case=t["case"],
                        run=run,
                        seed=t["seed"],
                        arm=t["arm"],
                        nomination=i,
                        witness=j,
                        first_proposal=first_idx,
                        other_proposal=other_idx,
                        start_nm=separation,
                        start1_center_nm=rms(first, center),
                        start2_center_nm=rms(other, center),
                        other_tail_center_max_nm=rms(x[j, -3:], center).max(),
                        different_root=int(left != right),
                    )


def save(out):
    data = list(rows())
    with out.open("x", newline="") as f:
        w = csv.DictWriter(f, list(data[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(data)


if __name__ == "__main__":
    save(Path(sys.argv[1]))
