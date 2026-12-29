"""Reference against independent reference. Never reads the holdout stream."""

import sys
from pathlib import Path

from protocol import SYSTEMS, losses
from samples import empirical, launches
from storage import table, timer


def develop(out):
    out.mkdir(parents=True, exist_ok=False)
    rows = []
    for case in SYSTEMS:
        for run in range(8):
            with timer(out, "reference_noise", case, run):
                pair = [empirical(case, launches(case, run, dev=d)) for d in range(2)]
                rows.append(dict(system=case, repeat=run, **losses(*pair)))
    table(out / "noise.csv", rows)


if __name__ == "__main__":
    develop(Path(sys.argv[1]))
