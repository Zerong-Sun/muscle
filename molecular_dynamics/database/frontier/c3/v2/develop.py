"""Calibrate the two continuous-time checks on a separate development stream."""

import sys
from pathlib import Path

import numpy as np
import reference
from design import EARLY, LAGS, TEST, TIMES
from measure import supremum
from panel import CASES, labels, stream, truth
from process import analytic

from archive import table, timer


def develop(out):
    out.mkdir(parents=True, exist_ok=False)
    rows = []
    for case in CASES:
        for rep in range(8):
            with timer(out, "dev_reference", case, rep):
                ctx, rates, cuts = truth(case, rep, dev=True)
                cuts = labels(cuts, ctx)
                raw = reference.holdout(
                    stream(case, rep, 4, dev=True), rates, cuts, ctx, TEST, LAGS
                )
                y = analytic(rates, cuts, ctx, TIMES, EARLY)
                t, j = (raw[k].reshape(len(ctx), TEST) for k in ("wait", "dest"))
                sup, inc = supremum(dict(**y, rates=rates, cuts=cuts), t, j)
                rows.append(dict(system=case, repeat=rep, survival_sup=sup, cif=inc))
    table(out / "noise.csv", rows)
    for k in ("survival_sup", "cif"):
        print(k, np.mean([r[k] for r in rows]), max(r[k] for r in rows))


if __name__ == "__main__":
    develop(Path(sys.argv[1]))
