"""Read only the two comparable B3 configurations, at a pinned Git version."""

import csv
import subprocess
from pathlib import Path

from study import ROOT, write

SHA = "f30e52c57de2d7e183c1aa388b97748c01fa4143"
PREFIX = "molecular_dynamics/database/frontier/b3/v4/results/2026-12-30"


def extract():
    for group in ["blind/crystal", "blind/replicas", "extension/additional"]:
        for method in ["shear", "selective"]:
            p = f"{PREFIX}/{group}-{method}/rounds.csv"
            lines = subprocess.check_output(
                ["git", "show", f"{SHA}:{p}"], cwd=ROOT, text=True
            )
            for r in csv.DictReader(lines.splitlines()):
                yield dict(
                    panel=group.split("/")[-1],
                    method=method,
                    **{
                        k: r[k]
                        for k in [
                            "run",
                            "round",
                            "steps",
                            "explore_s",
                            "verify_s",
                            "cpu_s",
                            "wall_s",
                        ]
                    },
                )


if __name__ == "__main__":
    write(Path(__file__).with_name("rounds.csv"), extract())
