"""Fail closed on split, budget, metric reconciliation and control outcomes."""

import sys
from collections import Counter
from pathlib import Path
from catalog import HERE, table
from select_method import winner
from run import build, sha
from split import rows as split_rows
import json, tempfile


def check(folder):
    def read(name):
        return table(folder / (name + ".csv"))

    rows = read("cases")
    assert all(x["case"] not in ("n05", "p07") for x in rows)
    assert Counter(x["panel"] for x in rows) == dict(dev=96, transfer=50, blind=14)
    assert len({x["case"] for x in rows}) == 48
    assert sum(int(x["steps"]) for x in rows) == 4800 * 5120
    assert all(int(x["steps"]) == 30 * 5120 for x in rows)
    primary = json.loads((HERE / "protocol.json").read_text())["primary"]
    assert winner(HERE / "selection.csv") == primary
    partitions = table(HERE / "split.csv")
    assert partitions == list(split_rows())
    with tempfile.TemporaryDirectory() as tmp:
        for stage in ("dev", "transfer"):
            base = Path(tmp) / stage
            build(base, stage == "transfer")
            for r in partitions:
                if r["panel"] == stage:
                    assert sha(base / "public" / (r["case"] + ".npy")) == r["sha"]
    assert all(
        not int(r["alert"])
        for r in rows
        if r["panel"] != "blind" and r["method"] in [primary, "compact"]
    )
    assert len(read("exposed")) == len({r["case"] for r in read("exposed")}) == 93
    assert len(set(r["family"] for r in partitions + read("overlap"))) == 48
    assert len(read("overlap")) == 7
    assert all(
        float(x["max_tm"]) < 0.5 and float(x["max_identity"]) < 0.30 for x in read("overlap")
    )
    assert len(read("same_segment")) == 88
    for r in read("unique"):
        assert int(r["unique_starts"]) == 48 and int(r["both"]) <= min(
            int(r["with_contacts"]), int(r["with_geometry"])
        )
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
    launches = read("departure")
    assert len(launches) == 88
    for x in launches:
        (row,) = [
            r
            for r in read("same_segment")
            if all(r[k] == x[k] for k in ("panel", "case", "method"))
        ]
        assert (
            int(x["raw_n"]) == 384
            and row["launches"] == x["n"]
            and x["last3"] == row["target_kept3"]
        )
        assert int(x["valid_far"]) <= int(x["raw_far"]) <= 384
        assert (
            int(x["first_and_last3"]) <= min(int(x["first3"]), int(x["last3"])) <= int(x["start3"])
        )
    near = read("nearby")
    for x in rows:
        if x["kind"] != "positive":
            continue
        subset = [r for r in near if all(x[k] == r[k] for k in ("panel", "case", "method"))]
        assert sum(int(r["match"]) for r in subset) == int(x["geometric_frames"])
    ranks = read("ranks")
    assert len(ranks) == 96
    for r in ranks:
        if int(r["match"]):
            (hit,) = [
                z
                for z in read("raw")
                if z["case"] == "z07"
                and z["method"] == r["method"]
                and z["seed"] == r["seed"]
                and z["index"] == r["index"]
            ]
            assert hit["target"] == r["target"]
            if r["chosen"] == r["index"]:
                assert hit["selected"] == r["rank"] == "1"
    assert sum(int(r["match"]) for r in read("lineage") if int(r["slot"]) < 4) == sum(
        int(x["geometric_frames"])
        for x in rows
        if x["method"] == primary and x["kind"] == "positive"
    )
    alert_rows = read("alerts")
    for c in rows:
        if c["panel"] == "blind":
            ids = {
                r["run"]
                for r in alert_rows
                if r["case"] == c["case"] and r["method"] == c["method"]
            }
            assert len(ids) == int(c["alert"])
    assert len(read("families")) == len(launches)
    assert len({r["family"] for r in read("families")}) == 26
    print("Verified 48 cases, 4800 runs, 93 released IDs, family isolation and stage counts.")


if __name__ == "__main__":
    check(Path(sys.argv[1]))
