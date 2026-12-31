"""Quantify public replay drift in the alternate NumPy environment."""

import csv
import sys
from pathlib import Path
from archive import write
import numpy as np

here = Path(__file__).resolve().parent
sys.path.insert(0, str(here.parent / "v2/transfer"))
import transfer

dest = Path(sys.argv[1])
transfer.run(dest)
rows = []
for f in sorted(dest.glob("*.csv")):
    if f.name == "costs.csv":
        continue
    with (
        f.open() as stream,
        (transfer.HERE / "results/2026-12-29/B1-transfer-001" / f.name).open() as original,
    ):
        a, b = list(csv.reader(stream)), list(csv.reader(original))
    assert len(a) == len(b) and a[0] == b[0]
    d = [
        abs(float(x) - float(y))
        for r, s in zip(a, b, strict=True)
        for x, y in zip(r, s, strict=True)
        if x != y
    ]
    rows.append(
        dict(
            numpy=np.__version__,
            file=f.name,
            rows=len(a) - 1,
            changed_numeric_cells=len(d),
            max_abs_difference=max(d, default=0),
        )
    )
write(Path(sys.argv[2]), rows)
