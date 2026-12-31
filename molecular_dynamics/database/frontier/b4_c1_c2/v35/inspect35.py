"""Summarize all starts after the pool was locked. No downstream data used."""

import csv
import json
import sys
from pathlib import Path
from time import perf_counter

import generate35 as g
import numpy as np
from report29 import diagnostic


def summarize(path, out):
    t = perf_counter()
    c = g.build()
    score, n, sha = diagnostic(g.DOMAIN, c)
    data = json.loads((path / "geometry.json").read_text())
    assert sha == data["source"]
    with np.load(path / "attempts.npz") as z:
        proj = score(z["paths"][:, -1][:, c.ca])
        q = z["angles"]
    rows = []
    for i, (r, p) in enumerate(zip(data["all_rows"], proj, strict=True)):
        nodes = r["nodes"]
        a, b, d = nodes[-1]["dist_nm"]
        bad = "|".join(str(k) for k, e in enumerate(nodes) if not e["ok"])
        rows.append(
            dict(
                attempt=i,
                id=r["id"],
                seed_index=r["start"],
                chosen=int(i in data["chosen"]),
                valid=int(r["valid"]),
                closed=int(r["closed"]),
                bad_nodes=bad,
                d26=a,
                d27=b,
                d29=d,
                loss=r["loss"],
                projection0=p[0],
                projection1=p[1],
                dev_hit=int((p < 0.5).all() and r["valid"]),
                n_contacts=n,
                bound_peak_rad=abs(q[i, -1, 57:62]).max(),
                max_bond_nm=max(e["bond_error_nm"] for e in nodes),
                max_ss_deg=max(e["ss_angle_deg"] for e in nodes),
                solve_screen_s=r["generation_s"] + r["screen_s"],
            )
        )
    with out.open("x") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    print(
        "zero_s",
        sum(r["solve_screen_s"] for r in rows[::6]),
        "zero_dev",
        sum(r["dev_hit"] for r in rows[::6]),
        "diagnostic_s",
        perf_counter() - t,
    )


if __name__ == "__main__":
    summarize(Path(sys.argv[1]), Path(sys.argv[2]))
