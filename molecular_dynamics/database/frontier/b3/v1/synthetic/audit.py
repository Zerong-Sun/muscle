"""After opening the labels, locate the first loss at each stage. Never imported in search."""

import sys
from collections import defaultdict
from pathlib import Path

from field import CASES, roots
from judge import check, read
from run import SEEDS, write_csv
from search import ARMS


def trace(out):
    check(out)
    predictions = read(out / "predictions.csv")
    reports = read(out / "scores" / "discoveries.csv")
    costs = read(out / "costs.csv")
    rows = []
    for case in CASES:
        for arm in ARMS:

            def selected(records, case=case, arm=arm):
                return [r for r in records if (r["case"], r["arm"]) == (case, arm)]

            hits = {r["seed"]: r["hit_labels"] for r in selected(reports)}
            stages = ("near", "candidate", "call", "matched")
            pairs = {stage: defaultdict(set) for stage in stages}
            for r in selected(predictions):
                seed = r["seed"]
                center = complex(float(r["x"]), float(r["y"]))
                for label, target in enumerate(roots(case), 1):
                    if abs(center - target) > 0.5:
                        continue
                    pairs["near"][seed].add(label)
                    if int(r["candidate"]):
                        pairs["candidate"][seed].add(label)
                    if int(r["call"]):
                        pairs["call"][seed].add(label)
                    if int(hits[seed][int(r["launch"])]) == label:
                        pairs["matched"][seed].add(label)
            tally = {}
            for stage, g in pairs.items():
                tally[stage] = sum(map(len, g.values()))
                tally[f"{stage}_all"] = sum(len(v) == len(roots(case)) for v in g.values())
            assert tally["matched"] == sum(int(r["unique"]) for r in selected(reports))
            rows.append(
                dict(
                    case=case,
                    arm=arm,
                    seeds=SEEDS,
                    targets=SEEDS * len(roots(case)),
                    **tally,
                    wall_s=round(sum(float(r["wall_s"]) for r in selected(costs)), 6),
                    cpu_s=round(sum(float(r["cpu_s"]) for r in selected(costs)), 6),
                )
            )
    return rows


if __name__ == "__main__":
    write_csv(Path(sys.argv[2]), trace(Path(sys.argv[1])))
