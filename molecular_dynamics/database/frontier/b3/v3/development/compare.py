"""Summarize the archived static development pools without pooling cohorts."""

import csv
import sys
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parent
NAMES = ["base", "modes", "response", "block", "radial", "adaptive", "selective"]


def main():
    out = []
    for name in NAMES:
        with (ROOT / (name + ".csv")).open() as f:
            data = list(csv.DictReader(f))
        assert len(data) == 108 and len({q["code"] for q in data}) == 1
        for kind in ("positive", "control"):
            rows = [r for r in data if r["kind"] == kind]
            totals = {
                k: sum(int(q[k]) for q in rows)
                for k in (
                    "raw",
                    "valid",
                    "eligible",
                    "chosen",
                    "chosen_eligible_hits",
                    "valid_total",
                    "eligible_total",
                    "chosen_eligible",
                    "selected_pairs_within_width",
                )
            }
            hits = Counter()
            for q in rows:
                hits[q["case"]] += int(q["raw"])
            out.append(
                dict(
                    method=name,
                    kind=kind,
                    runs=len(rows),
                    offers=64 * len(rows),
                    **totals,
                    hit_cases=" ".join(f"{k}({v})" for k, v in hits.items() if v),
                    cpu_s=sum(float(q["gen_cpu_s"]) for q in rows),
                )
            )
    w = csv.DictWriter(sys.stdout, fieldnames=list(out[0]))
    w.writeheader()
    w.writerows(out)


if __name__ == "__main__":
    main()
