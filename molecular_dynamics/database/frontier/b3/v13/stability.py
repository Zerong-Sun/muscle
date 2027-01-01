"""Count persistent closures and gate outcomes without conflating nomination with success."""

from pathlib import Path
from collections import Counter
from catalog import table, write
from audit import RESULT, BLIND
import sys


def rate(n, d):
    return round(n / d, 6) if d else ""


def counts(folder):
    cases = table(folder / "cases.csv")
    for label, m, kind in sorted({(r["panel"], r["method"], r["kind"]) for r in cases}):
        root = (BLIND if label == "blind" else RESULT / (label + "-" + m)) / m
        vals = [r for r in table(root / "scores/validation.csv") if r["kind"] == kind]
        counts = Counter(r[c] for r in vals for c in ("gate1", "gate2"))
        assert len(vals) == sum(
            int(x["nominated"])
            for x in cases
            if (x["panel"], x["method"], x["kind"]) == (label, m, kind)
        )
        attempts = sum(counts.values())
        yield dict(
            panel=label,
            method=m,
            kind=kind,
            nominations=len(vals),
            checks=attempts,
            near_A=counts["near_A"],
            near_A_rate=rate(counts["near_A"], attempts),
            contacts=counts["contacts"],
            passed=counts["pass"],
            others=attempts - counts["near_A"] - counts["contacts"] - counts["pass"],
            double=sum(int(r["both"]) for r in vals),
            double_rate=rate(sum(int(r["both"]) for r in vals), len(vals)),
            match_before=sum(int(r["tail_match"]) for r in vals),
            match_after=sum(int(r["matched_after_launch"]) for r in vals),
        )


def distinct(folder):
    # Branches may share a launch. Group by pool, seed and original index.
    selected = table(folder / "joint.csv")
    for c in table(folder / "same_segment.csv"):
        meta = {k: c[k] for k in ("panel", "case", "method")}
        starts = [
            r
            for r in selected
            if all(r[k] == v for k, v in meta.items()) and r["target_kept"] != ""
        ]

        def n(keep, hit):
            return len(
                {
                    (r["run"].split("_")[1], r["proposal"])
                    for r in starts
                    if int(r["target_kept"]) >= keep and int(r["hit_frames"]) >= hit
                }
            )

        yield dict(
            **meta,
            starts=len(starts),
            unique_starts=n(0, 0),
            with_contacts=n(3, 0),
            with_geometry=n(0, 1),
            both=n(3, 1),
        )


if __name__ == "__main__":
    folder = Path(sys.argv[1])
    write(folder / "rechecks.csv", list(counts(folder)))
    write(folder / "unique.csv", list(distinct(folder)))
