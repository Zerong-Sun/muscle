"""Reconcile independent visual estimates without training or editing archival labels."""

import csv
import json
import statistics
import sys
from pathlib import Path

D = Path(__file__).resolve().parent
OLD = D.parent / "paired_evidence"


def read(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def first(r):
    s = r["source"]
    lv = float(r["level"])
    if s == "BP4.png":
        row = next(
            k
            for k in read(D.parents[1] / "2026-12-25/alkali_external/fig4c.csv")
            if float(k["ph"]) == lv
        )
        return "BSP165-03", float(row["Q91R"]), float(row["WT"]), "stored_graph"
    if s == "XA.pdf":
        code, col = r["other_marker"].split()
        pid = {"a": "XynA-02", "b": "XynA-03", "c": "XynA-01"}[code]
        if col != "green":
            v = next(
                x
                for x in read(D / "interval_check.csv")
                if x["pair"] == pid and x["color"] == col and float(x["pH"]) == lv
            )
            return (
                pid,
                *[statistics.mean(float(v[k + "_" + b]) for b in ["lo", "hi"]) for k in "ab"],
                "interval_mid",
            )
        name = "XynA"
        arms = "DA"
    else:
        name = "XynR"
        arms = (
            r["reference_marker"] + r["other_marker"]
            if r["axis"] == "temp_C"
            else (
                "DB"
                if "triangle" in r["reference_marker"]
                else "EA"
                if "filled" in r["other_marker"]
                else "EC"
            )
        )
        pid = {"DB": "XynR-04", "EA": "XynR-06", "EC": "XynR-05"}[arms]
    return (
        pid,
        *[
            float(
                next(
                    x["graph_pct"]
                    for x in read(OLD / "readings.csv")
                    if x["source"] == name
                    and x["arm"] == arm
                    and x["axis"] == r["axis"]
                    and float(x["level"]) == lv
                )
            )
            for arm in arms
        ],
        "graph",
    )


def direction(delta):
    return 1 if delta > 6 else -1 if delta < -6 else 0


def run():
    vals = []
    errors = []
    for i, (r, t) in enumerate(
        zip(read(D / "reread_blank.csv"), read(D / "machine_read.csv"), strict=True), 2
    ):
        if any(r[k] != t[k] for k in list(r)[:7]):
            raise ValueError(i)
        pid, a, b, method = first(r)
        note = "missing"
        mx = ""
        x = t["reference_pct"]
        y = t["other_pct"]
        gap = ""
        if x and y:
            x = float(x)
            y = float(y)
            gap = round(x - y, 2)
            e = [round(abs(a - x), 3), round(abs(b - y), 3)]
            mx = max(e)
            errors.extend(e)
            if direction(a - b) * direction(gap) == -1:
                note = "opposite"
            elif direction(a - b) != direction(gap):
                note = "boundary"
            elif not direction(gap):
                note = "unresolved"
            else:
                note = "same"
        vals.append(
            dict(
                line=i,
                pair=pid,
                axis=r["axis"],
                level=r["level"],
                first_method=method,
                a1=a,
                b1=b,
                a2=x,
                b2=y,
                max_delta_pp=mx,
                gap1=a - b,
                gap2=gap,
                outcome=note,
                flag=t["ambiguous"],
            )
        )
    from collections import Counter

    summary = {
        "rows": len(vals),
        "points": len(errors),
        "outcome": Counter(v["outcome"] for v in vals),
        "ambiguous": Counter(v["flag"] for v in vals),
        "median_abs_pp": statistics.median(errors),
        "max_abs_pp": max(errors),
        "within3": sum(x <= 3 for x in errors),
    }
    return vals, summary


if __name__ == "__main__":
    import io

    rows, summary = run()
    buf = io.StringIO()
    w = csv.DictWriter(buf, fieldnames=list(rows[0]), lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
    for name, s in [
        ("reader_comparison.csv", buf.getvalue()),
        ("reader_summary.json", json.dumps(summary, indent=2, sort_keys=True) + "\n"),
    ]:
        if "--write" in sys.argv:
            (D / name).write_text(s)
        elif (D / name).read_text() != s:
            raise ValueError(name)
    print(summary)
