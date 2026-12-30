"""Link actual two-launch outcomes to the cost of each B3 validation round."""

import csv
import subprocess
import sys
from collections import Counter, defaultdict
from pathlib import Path

from d2.v2.extract import PREFIX, SHA
from study import ROOT, read, write

HERE = Path(__file__).parent


def extract():
    for group in ["blind/crystal", "blind/replicas", "extension/additional"]:
        for method in ["shear", "selective"]:
            name = f"{PREFIX}/{group}-{method}/scores/validation.csv"
            data = subprocess.check_output(
                ["git", "show", f"{SHA}:{name}"], cwd=ROOT, text=True
            )
            for r in csv.DictReader(data.splitlines()):
                assert int(r["both"]) == int(r["gate1"] == r["gate2"] == "pass")
                yield dict(
                    panel=group.split("/")[-1],
                    method=method,
                    **{
                        k: r[k]
                        for k in [
                            "run",
                            "case",
                            "kind",
                            "round",
                            "node",
                            "gate1",
                            "gate2",
                            "matched_after_launch",
                            "status",
                        ]
                    },
                )


def calculate(out):
    rounds = read(HERE.parent / "rounds.csv")
    nominations = read(HERE / "nominations.csv")
    keys = defaultdict(list)
    for r in nominations:
        keys[(r["method"], r["run"], r["round"])].append(r)
    assert all(len(g) <= 2 for g in keys.values())
    counts = Counter(
        (r["method"], r["run"])
        for r in nominations
        if r["gate1"] == r["gate2"] == "pass"
    )
    for r in read(HERE.parents[1] / "v1/replay.csv"):
        assert counts[
            r["method"], "_".join(r[k] for k in ["case", "seed", "arm"])
        ] == int(r["both_pass"])
    results = []
    for panel in sorted({r["panel"] for r in rounds}):
        for stage in ["all", "1", "2", "3", "4"]:
            group = [
                r
                for r in rounds
                if r["panel"] == panel and stage in ["all", r["round"]]
            ]
            obs = [v for r in group for v in keys[r["method"], r["run"], r["round"]]]
            first = [v for v in obs if v["gate1"] == "pass"]
            second = [v for v in obs if v["gate2"] == "pass"]
            both = [v for v in first if v["gate2"] == "pass"]
            results.append(
                dict(
                    panel=panel,
                    stage=stage,
                    rounds=len(group),
                    nominations=len(obs),
                    first=len(first),
                    second=len(second),
                    both=len(both),
                    lost_on_second=len(first) - len(both),
                    joint_rate=len(both) / len(obs) if obs else "",
                    independent_rate=len(first) * len(second) / len(obs) ** 2
                    if obs
                    else "",
                    matched=sum(v["matched_after_launch"] == "1" for v in both),
                    calibration_slots=4 * len(group) - 2 * len(obs),
                    round_cpu_s=sum(float(r["verify_s"]) for r in group),
                )
            )
    assert sum(r["nominations"] for r in results if r["stage"] == "all") == len(
        nominations
    )
    write(out / "paired.csv", results)


if __name__ == "__main__":
    if "--extract" in sys.argv:
        write(HERE / "nominations.csv", extract())
    calculate(HERE)
