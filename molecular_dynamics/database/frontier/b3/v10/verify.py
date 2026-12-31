"""Check the public split, window intersections and the raw hit ledger."""

from catalog import table, HERE, digest
from select_method import winner
import json, sys
from pathlib import Path
from collections import Counter


def check(path):
    rows = table(path / "cases.csv")
    assert not any(x["case"] == "n05" for x in rows)
    assert Counter(x["panel"] for x in rows) == dict(dev=84, transfer=14, blind=14)
    assert sum(int(x["steps"]) for x in rows) == 3360 * 5120
    assert sum(int(x["confirmed"]) for x in rows) == 0
    assert [(x["case"], x["method"]) for x in rows if int(x["alert"])] == [("r01", "pivot")]
    assert winner(HERE / "selection.csv") == "cross"
    points = table(path / "joint.csv")
    hits = [x for x in points if int(x["target_kept"] or 0) >= 3 and int(x["hit_frames"])]
    assert len(hits) == 1
    event = hits[0]
    assert (event["run"], event["node"], event["target_kept"], event["last3"]) == (
        "p07_31906_direct",
        "18",
        "4",
        "2",
    )
    linked = table(path / "lineage.csv")
    tail = [x for x in linked if x["run"] == event["run"] and x["node"] == event["node"]][-3:]
    assert [int(x["match"]) for x in tail] == [0, 1, 1]
    assert all(float(x["dist_B"]) <= 0.14 and float(x["dist_A"]) >= 0.15 for x in tail)
    assert float(tail[0]["local_ratio"]) > 0.6
    assert len(set(x["target_pairs"] for x in tail)) == 1
    assert all(
        x["gate"] == "near_A" for x in linked if x["panel"] == "dev" and x["node"] in ("20", "21")
    )
    raw = table(path / "raw.csv")
    for x in table(path / "coverage.csv"):
        if x["scope"] == "raw":
            assert int(x["match"]) == sum(
                all(x[k] == r[k] for k in ("case", "panel", "method")) for r in raw
            )
    assert [(x["case"], x["target"], x["selected"]) for x in raw if x["panel"] == "blind"] == [
        ("z07", "1", "0")
    ]
    assert [x["case"] for x in rows if x["panel"] == "blind" and int(x["geometric_frames"])] == [
        "z06"
    ]
    assert len(table(path / "exposed.csv")) == 72
    for item in table(HERE / "exam/cases.csv"):
        prior = item["pdb"] in {r["pdb"] for r in table(HERE.parent / "v9/catalog.csv")}
        print(item["case"], item["pdb"], "v9" if prior else "v10", item["label"])
    print("Verified matched windows, full budget, case split, control failures and raw hits.")


if __name__ == "__main__":
    check(Path(sys.argv[1]))
