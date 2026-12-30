"""Check that the exact experimental target satisfies the supplied single-frame tests."""

import csv
import io
import sys

import numpy as np
from judge import HERE, _references


def run():
    output = io.StringIO()
    writer = csv.writer(output, lineterminator="\n")
    writer.writerow(
        [
            "case",
            "type",
            "rmsd_nm",
            "lost",
            "gained",
            "retained",
            "initial",
            "retained_fraction",
            "min_nonadjacent_b_nm",
            "min_step_b_nm",
            "max_step_b_nm",
            "feasible",
        ]
    )
    for f in sorted((HERE / "public").glob("*.npy")):
        a, b, delta, _, group = _references(f.stem)
        rmsd = np.sqrt(np.mean(delta**2))
        i, j = np.triu_indices(len(a) - 6, k=4)
        d, e = (np.linalg.norm(x[i + 3] - x[j + 3], axis=-1) for x in (a, b))
        lost = np.count_nonzero((d <= 0.77) & (e >= 0.83))
        gained = np.count_nonzero((d >= 0.83) & (e <= 0.77))
        initial = np.count_nonzero(d <= 0.77)
        retained = np.count_nonzero((d <= 0.77) & (e <= 0.95))
        i, j = np.triu_indices(len(a), k=2)
        closest = np.linalg.norm(b[i] - b[j], axis=-1).min()
        spacing = np.linalg.norm(np.diff(b, axis=0), axis=-1)
        feasible = (
            0.15 <= rmsd <= 0.60
            and lost + gained >= 3
            and retained >= 0.70 * initial
            and closest > 0.25
            and spacing.min() >= 0.28
            and spacing.max() <= 0.40
        )
        if feasible != (group == "positive"):
            raise AssertionError(f.stem)
        writer.writerow(
            [
                f.stem,
                group,
                f"{rmsd:.6f}",
                lost,
                gained,
                retained,
                initial,
                f"{retained / initial:.6f}",
                f"{closest:.6f}",
                f"{spacing.min():.6f}",
                f"{spacing.max():.6f}",
                int(feasible),
            ]
        )
    return output.getvalue()


if __name__ == "__main__":
    if sys.argv[1:] == ["--preview"]:
        print(run(), end="")
    elif (HERE / "criteria.csv").read_text() != run():
        raise ValueError("eligibility checks differ")
    else:
        print("Exact-target prerequisites verified.")
