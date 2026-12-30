"""Within-domain uncertainty from the two references and sixteen purchase permutations."""

from collections import defaultdict
from pathlib import Path

import numpy as np
from study import read, write

H = Path(__file__).parent / "results/2026-12-30"


def main():
    groups = defaultdict(list)
    for r in read(H / "r01/ablation.csv"):
        for metric in ["new", "rare", "calibration"]:
            groups[r["domain"], r["cap"], r["arm"], metric].append(float(r[metric]))
    rng = np.random.default_rng(38)
    i = rng.integers(2, size=(5000, 2, 1))
    j = rng.integers(16, size=(5000, 1, 16))
    rows = []
    for (domain, cap, arm, metric), v in groups.items():
        m = np.array(v).reshape(2, 16)
        samples = m[i, j].mean((1, 2))
        rows.append(
            dict(
                domain=domain,
                cap=cap,
                arm=arm,
                metric=metric,
                mean=m.mean(),
                lo=np.quantile(samples, 0.025),
                hi=np.quantile(samples, 0.975),
            )
        )
    write(H / "domains.csv", rows)


if __name__ == "__main__":
    main()
