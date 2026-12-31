"""Post hoc all-knot localization. No new fitting or reranking."""

import argparse
import csv
from pathlib import Path

import assess as a
import coordinates as c
import numpy as np
import quality as q


def inspect(out, dest):
    with (out / "analysis/interface.csv").open() as f:
        lookup = {
            (int(x["path"]), int(x["node"]), int(x["repeat"]), int(x["frame"])): float(x["q"])
            for x in csv.DictReader(f)
        }
    raw, dirs, xyz, _ = a.archive(out)
    left, right = c.RES[15]["HE2"], c.RES[42]["HA"]
    assert "PHE" in c.LINES[left] and "TYR" in c.LINES[right]
    nodes = []
    reversals = []
    for i, d in enumerate(dirs):
        for j in range(5):
            x = raw[i, j]
            z = xyz[i, j]
            pre = q.inspect(x)
            bad = (c.volume(z) * c.HAND <= 0).any((0, 1))
            ha = c.volume(x, q.HA) * c.HAND >= 0
            omega = q.omega(x)

            def labels(which):
                return "|".join(c.LINES[k][17:26].strip() for k in c.CHIRAL[which, 1])

            suspect = np.flatnonzero(np.minimum(omega, 180 - omega) > 30)
            nodes.append(
                dict(
                    path=i,
                    node=j,
                    direction=d,
                    pre_wrong_ha=labels(ha),
                    flipped_sites=labels(bad),
                    raw_nonplanar=pre["omega_nonplanar"],
                    raw_cis=pre["omega_cis"],
                    nonplanar_bonds="|".join(f"{595+r}-{596+r}" for r in suspect),
                    raw_distance_he2_610_ha_637_nm=c.norm(x[left] - x[right]),
                    raw_q=lookup[i, j, -1, -1],
                    first_final_q=lookup[i, j, 0, 5],
                    second_final_q=lookup[i, j, 1, 5],
                )
            )
        for k, t, stage in [
            (-1, -1, "raw"),
            (0, 0, "minimized"),
            (1, 0, "minimized"),
            (0, 5, "end"),
            (1, 5, "end"),
        ]:
            diff = np.diff([lookup[i, j, k, t] for j in range(5)]) * d
            reversals.append(
                dict(
                    path=i,
                    direction=d,
                    repeat=k,
                    stage=stage,
                    monotone=int(diff.min() >= 0),
                    minimum=diff.min(),
                    **{f"step_{j}_{j+1}": val for j, val in enumerate(diff)},
                )
            )
    a.e.table(dest / "diagnosis.csv", nodes)
    a.e.table(dest / "increments.csv", reversals)


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("out", type=Path)
    directory = cli.parse_args().out
    inspect(directory, directory)
