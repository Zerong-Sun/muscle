"""Decompose departure failures after release, with one row per positive case and method."""

from collections import Counter
from pathlib import Path
import sys
import json
import tempfile

import numpy as np

from audit import (
    HERE,
    RESULT,
    BLIND,
    DEV,
    build,
    table,
    write,
    decode,
    squared_errors,
    Geometry,
    change,
)


def analyze(part, panel, method):
    root = (BLIND if part == "blind" else RESULT / (part + "-" + method)) / method
    rounds = table(root / "rounds.csv")
    groups = {}
    pools = {}
    for r in table(root / "scores/discoveries.csv"):
        if r["kind"] != "positive" or r["arm"] not in ("direct", "hybrid"):
            continue
        key = r["case"]
        a, x, nodes, pool, _, features = decode(
            root, panel / "public", [v for v in rounds if v["run"] == r["run"]]
        )
        if r["arm"] == "direct":
            radius = np.sqrt(squared_errors(pool, a).mean(1))
            good = (features[:, 0] > 0) & (features[:, 1] >= 0.70) & (features[:, 3] <= 0.60)
            pools.setdefault(key, []).append(
                (
                    len(pool),
                    int((radius >= 0.15).sum()),
                    int(((radius >= 0.15) & good).sum()),
                    radius.max(),
                )
            )
        g = Geometry(a)
        b = np.load(panel / "sealed" / (key + ".npy"))
        target = change(g, b)
        rows = groups.setdefault(key, [])
        for i, node in enumerate(nodes):
            if i % 8 >= 4 or node["parent"] >= 0 or node["proposal"] < 0:
                continue
            start = pool[node["proposal"]]
            distance = np.sqrt(squared_errors(np.concatenate([start[None], x[i]]), a).mean(1))
            contact = change(g, start) & target
            rows.append(
                (
                    node["gate"],
                    distance[0],
                    distance[1],
                    distance[-3:].min(),
                    int(contact.sum()) >= 3,
                    int((contact & change(g, x[i, 0])).sum()) >= 3,
                    int((contact & change(g, x[i, -3:]).all(0)).sum()) >= 3,
                    int((contact & change(g, x[i, [0, 2, 3, 4]]).all(0)).sum()) >= 3,
                )
            )
    for k, v in sorted(groups.items()):
        assert len(v) == 96 and len(pools[k]) == 6
        gates = Counter(z[0] for z in v)
        arr = np.array([z[1:] for z in v])
        yield dict(
            panel=part,
            case=k,
            method=method,
            raw_n=sum(x[0] for x in pools[k]),
            raw_far=sum(x[1] for x in pools[k]),
            valid_far=sum(x[2] for x in pools[k]),
            max_nm=max(x[3] for x in pools[k]),
            n=len(v),
            start_far=(arr[:, 0] >= 0.15).sum(),
            first_far=(arr[:, 1] >= 0.15).sum(),
            tail_far=(arr[:, 2] >= 0.15).sum(),
            near_A=gates["near_A"],
            start3=arr[:, 3].astype(int).sum(),
            first3=arr[:, 4].astype(int).sum(),
            last3=arr[:, 5].astype(int).sum(),
            first_and_last3=arr[:, 6].astype(int).sum(),
        )


if __name__ == "__main__":
    out = Path(sys.argv[1])
    rows = []
    with tempfile.TemporaryDirectory() as tmp:
        for stage in ["dev"] if sys.argv[2:] == ["dev"] else ["dev", "transfer", "blind"]:
            panel = HERE / "exam" if stage == "blind" else Path(tmp) / stage
            if stage != "blind":
                build(panel, stage == "transfer")
            for m in (
                DEV
                if stage == "dev"
                else json.loads((HERE / "protocol.json").read_text())["methods"]
            ):
                rows += list(analyze(stage, panel, m))
    write(out / "departure.csv", rows)
