"""Exploratory checks on archived V3 observations. They cannot change the frozen verdict."""

import csv
import json

import numpy as np
import study as s


def records(name):
    with (s.OUT / "analysis" / (name + ".csv")).open() as f:
        return list(csv.DictReader(f))


def centers(rows):
    """Leave one pair out for each coefficient of the known zero-mean mass error."""
    rest = rows.sum(0) - rows
    c = rest[:, :2] / rest[:, 2:]
    adj = rows[:, :2] - c * (rows[:, 2:] - 1)
    return adj.mean(0)


def analyze():
    data = {}
    events = records("events")
    for arm in s.ARMS:
        boxes = [x for x in records("boxes") if x["arm"] == arm]
        pair = np.zeros((15, 3))
        for row in boxes:
            pair[int(row["pair"])] += (
                np.array([float(row[k]) for k in ("rmsd_nm", "retention", "mass")]) / 2
            )
        cost = [x for x in records("costs") if x["arm"] == arm]
        timing = {k: sum(float(x[k]) for x in cost) for k in cost[0] if k.endswith("_s")}
        ancestry = [x for x in records("ancestry") if x["arm"] == arm]
        hits = [x for x in events if x["arm"] == arm and int(x["first_frame"])]
        data[arm] = dict(
            hits=len(hits),
            pairs_with_hit=len({x["pair"] for x in hits}),
            parents=sum(int(x["distinct"]) for x in ancestry),
            shifted=sum(int(x["biased"]) for x in ancestry),
            weight_ess_mean=float(np.mean([float(x["weight_ess"]) for x in ancestry])),
            time_s=timing,
            terminal_raw=pair.mean(0)[:2].tolist(),
            terminal_centered=centers(pair).tolist(),
        )
    idx, labels = s.index()
    with np.load(s.SOURCE / "start.npz") as inp:
        source = s.origin(inp["explicit"], idx)
    matched = 0
    shifted_hit = 0
    # The recorded run had no prefix confirmations in the joint arm.
    for row in events:
        if row["arm"] != "joint" or not int(row["first_frame"]):
            continue
        parent, child = int(row["parent"]), int(row["child"])
        assert child >= 0
        pair, side = int(row["pair"]), int(row["side"])
        path = s.OUT / f"joint-{pair % 3}" / f"p{pair:02d}-{side}.npz"
        with np.load(path) as x:
            _, site, _, _ = s.progress(x["pre"], source)
            matched += int(labels[site[parent]] in row["sites"].split("|"))
            shifted_hit += int(x["shift"][child])
    data["joint"]["target_matches_hit_site"] = matched
    data["joint"]["shifted_hits"] = shifted_hit
    return data


if __name__ == "__main__":
    print(json.dumps(analyze(), indent=2, allow_nan=False))
