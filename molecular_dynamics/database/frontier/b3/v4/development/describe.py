"""Display descriptive statistics for the full library after scoring."""

# ruff: noqa: E402
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from report import group, read, totals


def describe(d):
    summary = read(d / "summary.csv")
    for split, rows in group([x for x in summary if x["reused"] == "0"], "split").items():
        print(
            split,
            totals(rows, "runs exposure_steps confirmed alert"),
            round(sum(float(r["cpu_s"]) for r in rows), 2),
        )
    for r in summary:
        print(
            r["panel"],
            r["method"],
            *(
                r[k]
                for k in (
                    "raw_match selected_match geometric_tails nominated_match "
                    "confirmed alert nominated both_pass independent_repeat cpu_s"
                ).split()
            ),
        )
    for (k, m), rows in group(read(d / "diversity.csv"), "case", "method").items():
        if k in ("h02", "h04", "t10") or (rows[0]["split"] != "development" and m == "shear"):
            print(
                k,
                m,
                totals(rows, "near_points")["near_points"],
                round(min(float(x["nearest_nm"]) for x in rows), 4),
                round(np.mean([float(x["main_axis_fraction"]) for x in rows]), 4),
            )
    for (k, m), rows in group(read(d / "diversity.csv"), "panel", "method").items():
        if m in ("shear", "selective"):
            print(k, m, totals(rows, "selected near_points near_pairs"))
    for (k, m), rows in group(read(d / "matched.csv"), "case", "method").items():
        if k == "h02":
            print(
                k,
                m,
                len(rows),
                totals(rows, "both matched_after_launch"),
                sum(r["status"] == "confirmed" for r in rows),
            )


if __name__ == "__main__":
    describe(Path(sys.argv[1]))
