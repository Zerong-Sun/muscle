"""Post-hoc geometry checks. No acceptance flags or structures are modified."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
from time import perf_counter

import numpy as np

if __package__:
    from . import score37 as score
else:
    import score37 as score


def check(root, domain):
    rows = score.rows(root / domain / "shots.csv")
    geom = score.ref.Geometry(domain)
    with np.load(root / domain / "shots.npz") as data:
        xs, ys = data["x"], data["y"]
    items = []
    for i, (r, x, y) in enumerate(zip(rows, xs, ys, strict=True)):
        source = score.ref.dist(x, geom.edges)
        target = score.ref.dist(y, geom.edges)
        pep = score.ref.dist(y, geom.pep)
        items.append(
            dict(
                domain=domain,
                index=i,
                k=r["k"],
                fs=int(r["fs"]),
                trial=r["trial"],
                supported=int(int(r["s"]) * int(r["end"]) == -1),
                accepted=int(r["accept"]),
                source_gate=int(geom.gate(x)),
                target_gate=int(geom.gate(y)),
                max_heavy_change_nm=abs(target - source).max(),
                heavy_bad=int(((target < geom.lo) | (target > geom.hi)).sum()),
                peptide_bad=int(((pep < 0.115) | (pep > 0.155)).sum()),
                flips=int((geom.sign * score.ref.triple(y, geom.hands) <= 0).sum()),
            )
        )
    return items


def run(root, out):
    start = perf_counter()
    records = [r for name in score.DOMAINS for r in check(root, name)]
    summary = []
    for t in score.TIMES:
        group = [r for r in records if r["fs"] == t and r["supported"]]
        summary.append(
            dict(
                fs=t,
                supported=len(group),
                input_ok=sum(r["source_gate"] for r in group),
                target_ok=sum(r["target_gate"] for r in group),
                accepted_both_ok=sum(
                    r["source_gate"] * r["target_gate"] * r["accepted"] for r in group
                ),
                median_max_heavy_change_nm=np.median([r["max_heavy_change_nm"] for r in group])
                if group
                else None,
                bad_heavy=sum(r["heavy_bad"] > 0 for r in group),
                bad_peptide=sum(r["peptide_bad"] > 0 for r in group),
                flipped=sum(r["flips"] > 0 for r in group),
            )
        )
    out.mkdir(exist_ok=False, parents=True)
    score.save(out / "checks.csv", records)
    score.save(out / "summary.csv", summary)
    (out / "time.json").write_text(json.dumps(dict(elapsed_s=perf_counter() - start)) + "\n")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("root", type=Path)
    p.add_argument("out", type=Path)
    args = p.parse_args()
    run(args.root, args.out)
