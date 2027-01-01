"""Post-release only. Keep all positive families, including those with no near-B frames."""

import sys
from pathlib import Path
from collections import Counter
import numpy as np
from audit import HERE, BLIND, table, write, decode, squared_errors, Geometry, change
from readback import nominations


def families(out):
    known = {r["case"]: r["family"] for r in table(HERE / "split.csv") + table(out / "overlap.csv")}
    near = table(out / "nearby.csv")
    joint = table(out / "same_segment.csv")
    for x in table(out / "departure.csv"):

        def same(y):
            return all(x[k] == y[k] for k in ("panel", "method", "case"))

        subset = [r for r in near if same(r)]
        close = [float(r["local_ratio"]) for r in subset if int(r["closer"])]
        (events,) = [r for r in joint if same(r)]
        yield dict(
            **x,
            family=known[x["case"]],
            in_radius=len(subset),
            closer=len(close),
            local_min=min(close, default=""),
            hits=sum(int(r["match"]) for r in subset),
            joint=events["joint"],
        )


def alerts(out):
    controls = [r for r in table(out / "cases.csv") if r["panel"] == "blind" and int(r["alert"])]
    for c in controls:
        p = BLIND / c["method"]
        rounds = table(p / "rounds.csv")
        cases = [
            r
            for r in table(p / "scores/discoveries.csv")
            if r["case"] == c["case"] and int(r["alert"] or 0)
        ]
        assert len(cases) == int(c["alert"])
        for t in cases:
            a, x, nodes, pool, _, _ = decode(
                p, HERE / "exam/public", [r for r in rounds if r["run"] == t["run"]]
            )
            g = Geometry(a)
            for j, pair, others in nominations(nodes, x):
                if not others or not all(nodes[i]["gate"] == "pass" for i in pair):
                    continue

                def origin(i):
                    return nodes[nodes[i]["root"]]["proposal"]

                k = min(others)
                left, right = origin(j), origin(k)
                assert nodes[j]["root"] != nodes[k]["root"]
                tail = x[j, -3:]
                partner = x[k, -3:]
                delta = squared_errors(tail, a).mean(0)
                shared = (change(g, tail).all(0) & change(g, partner).all(0)).sum()
                yield dict(
                    case=t["case"],
                    method=c["method"],
                    run=t["run"],
                    seed=t["seed"],
                    arm=t["arm"],
                    node=j,
                    partner=k,
                    index=left,
                    other_index=right,
                    initial_pair_nm=np.sqrt(squared_errors(pool[left][None], pool[right]).mean())
                    if min(left, right) >= 0
                    else "",
                    peak_position=int(delta.argmax()) + 4,
                    peak_nm=np.sqrt(delta.max()),
                    shared_changes=shared,
                    tail_min_A_nm=np.sqrt(squared_errors(tail, a).mean(1)).min(),
                )


if __name__ == "__main__":
    folder = Path(sys.argv[1])
    write(folder / "families.csv", list(families(folder)))
    rows = list(alerts(folder))
    if rows:
        write(folder / "alerts.csv", rows)
