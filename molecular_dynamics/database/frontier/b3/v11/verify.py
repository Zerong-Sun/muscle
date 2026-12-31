"""Fail closed on split, budget, metric reconciliation and control outcomes."""

import sys
from collections import Counter
from pathlib import Path
from catalog import HERE, table
from select_method import winner


def check(folder):
    def read(name):
        return table(folder / (name + ".csv"))

    rows = read("cases")
    assert all(x["case"] not in ("n05", "p07") for x in rows)
    assert Counter(x["panel"] for x in rows) == dict(dev=78, transfer=28, blind=14)
    assert len({x["case"] for x in rows}) == 34
    assert sum(int(x["steps"]) for x in rows) == 3600 * 5120
    assert all(int(x["steps"]) == 30 * 5120 for x in rows)
    assert winner(HERE / "selection.csv") == "clasp"
    assert sum(int(x["confirmed"]) for x in rows) == 0
    assert {
        (x["panel"], x["case"], x["method"]): int(x["alert"]) for x in rows if int(x["alert"])
    } == {
        ("dev", "p01", "latch"): 3,
        ("dev", "r01", "latch"): 3,
        ("dev", "p02", "latch"): 1,
        ("dev", "r01", "bundle"): 2,
    }
    assert len(read("exposed")) == 79 and len({r["case"] for r in read("exposed")}) == 79
    assert len(read("overlap")) == 7
    assert all(
        float(x["max_tm"]) < 0.5 and float(x["max_identity"]) < 0.30 for x in read("overlap")
    )
    assert all(int(r["joint"]) == 0 for r in read("same_segment"))
    assert all(int(r["both"]) == 0 and int(r["unique_starts"]) == 48 for r in read("unique"))
    for x in read("summary"):
        part, m, k = (x[t] for t in ("panel", "method", "kind"))

        def group(name):
            return [
                r
                for r in read(name)
                if r["panel"] == part and r["method"] == m and r.get("kind", k) == k
            ]

        (r,) = group("rechecks")
        assert r["nominations"] == x["nominated"] and r["double"] == x["both_pass"]
        if k == "positive":
            assert len(group("raw")) == int(x["raw_match"])
            assert sum(int(z["selected"]) for z in group("raw")) == int(x["selected_match"])
            assert sum(int(z["target_kept3"]) for z in group("same_segment")) == int(
                x["target_kept3"]
            )
        if part == "blind":
            assert int(x["rounds_at_half_s"]) == int(x["runs"]) * 4
    near = read("nearby")
    assert len(near) == 112 and sum(int(r["closer"]) for r in near) == 21
    assert min(float(r["local_ratio"]) for r in near if int(r["closer"])) > 0.6
    assert len(read("ranks")) == 16 and all(int(x["rank"]) > 1 for x in read("ranks"))
    assert sum(int(x["match"]) for x in read("lineage") if int(x["slot"]) < 4) == 21
    print("Verified 34 cases, 3600 runs, 79 released IDs and all stage-specific counts.")


if __name__ == "__main__":
    check(Path(sys.argv[1]))
