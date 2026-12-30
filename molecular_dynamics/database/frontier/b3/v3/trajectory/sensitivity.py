"""Post-selection diagnostics only. Never used to rank or discard an endpoint."""

import csv
import sys
from pathlib import Path

import numpy as np
from judge import _references, judge
from select_panel import DATA, HERE, csv_file, longest, squared


def diagnose(out):
    tests = []
    with (HERE / "cases.csv").open() as f:
        rows = list(csv.DictReader(f))
    for row in rows:
        tag = row["case"]
        a, b, d, m, group = _references(tag)
        if group != "positive":
            continue
        with np.load(DATA / (row["domain"] + ".npz")) as z:
            ref = z["refs"]
        rng = np.random.default_rng(292012)
        for rep in (3, 4):
            x = ref[rep, 50:]
            _, mask, err = judge(tag, x)
            tight = mask & (err <= 0.10)
            sequence = np.repeat(a[None], 3, axis=0)
            assert not judge(tag, sequence)[1].any()
            values = {}
            for cut in (3, 6, 9):
                extra = cut - 3
                aa = a[extra : len(a) - extra]
                bb = b[extra : len(b) - extra]
                values[f"rmsd_cut{cut}_nm"] = round(float(np.sqrt(squared(aa[None], bb).mean())), 7)
            max_ordered = longest(mask)[0]
            shuffled = np.array([longest(rng.permutation(mask))[0] for _ in range(999)])
            tests.append(
                dict(
                    case=tag,
                    replica=rep,
                    **values,
                    raw_match=int(mask.sum()),
                    tight_match=int(tight.sum()),
                    raw_longest=max_ordered,
                    shuffled_median=int(np.median(shuffled)),
                    shuffled_at_least_observed=int((shuffled >= max_ordered).sum()),
                )
            )
    csv_file(out / "sensitivity.csv", tests)


if __name__ == "__main__":
    diagnose(Path(sys.argv[1]))
