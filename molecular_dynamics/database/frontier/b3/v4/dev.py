"""Evaluate a development variant using the original search and scorer."""

import sys

from judge_runs import judge
from stage import HERE, PANELS, run, sha


def evaluate(p, m):
    if p not in ("domains", "heldout", "trajectory", "experimental"):
        raise ValueError("not development")
    folder = HERE / "results/2026-12-30/development" / f"{p}-{m}"
    run(p, m, folder)
    judge(p, m, folder, sha(folder / "freeze.json"), sha(PANELS[p] / "seal.sha256"))


if __name__ == "__main__":
    evaluate(*sys.argv[1:])
