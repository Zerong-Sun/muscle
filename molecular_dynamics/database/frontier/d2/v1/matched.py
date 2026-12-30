"""Post-hoc: truncate each frozen policy to the same per-case historical wall budget."""

from collections import defaultdict
from pathlib import Path

import numpy as np
from d2.v1.run import arm, key
from study import read, write

H = Path(__file__).parent


def main():
    allocation = read(H / "results/2026-12-30/r02/allocation.csv")
    pool = defaultdict(list)
    for r in read(H / "replay.csv"):
        pool[r["case"]].append(float(r["wall_s"]))
    groups = defaultdict(list)
    for r in allocation:
        groups[r["case"], r["rotation"], r["policy"]].append(r)
    judge = {(r["case"], arm(r), int(r["seed"])): r for r in read(H / "judge.csv")}
    rows = []
    for (case, rot, policy), runs in groups.items():
        for n in [3, 6, 9]:
            cap = n * np.median(pool[case])
            time = 0
            completed = []
            for r in runs:
                price = float(r["wall_s"]) + float(r["decision_s"])
                if time + price > cap:
                    break
                time += price
                completed.append(judge[key(r)])
            field = "confirmed" if judge[key(runs[0])]["kind"] == "positive" else "alert"
            rows.append(
                dict(
                    case=case,
                    rotation=rot,
                    policy=policy,
                    multiple=n,
                    cap_s=cap,
                    used_s=time,
                    runs=len(completed),
                    endpoint=field,
                    positive=int(any(int(v[field]) for v in completed)),
                )
            )
    write(H / "results/2026-12-30/matched.csv", rows)


if __name__ == "__main__":
    main()
