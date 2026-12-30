"""Post-score frame checks for every target-matching nomination or control alarm on new panels."""

import csv
import importlib
import sys
from pathlib import Path

from report import PANELS, D, batches, decode, group, read, rms


def detail(meta, run, folder, rounds, records):
    from model import Geometry

    panel = PANELS[meta["panel"]]
    judge = importlib.import_module(panel.name + ".judge").judge
    a, frames, nodes, pool, _, _ = decode(folder, panel / "public", rounds)
    g = Geometry(a)

    def start(i):
        p = nodes[nodes[i]["root"]]["proposal"]
        return pool[p].astype(float) if p >= 0 else a

    for x in records:
        k = int(x["node"])
        center = frames[k, -1]
        for j in map(int, x["other_nodes"].split()):
            u, v = start(k), start(j)
            yield (
                "pairs",
                dict(
                    **meta,
                    run=run,
                    status=x["status"],
                    node=k,
                    other=j,
                    root1=nodes[k]["root"],
                    root2=nodes[j]["root"],
                    start_nm=rms(v, u),
                    start1_center_nm=rms(u, center),
                    start2_center_nm=rms(v, center),
                ),
            )
        if x["tail_match"] != "1":
            continue
        for role, i in [
            ("nominee", k),
            ("check1", int(x["launch1"])),
            ("check2", int(x["launch2"])),
        ]:
            tail = frames[i, -3:]
            _, match, err = judge(x["case"], tail)
            legal, retained, changes, radius = g.features(tail)
            assert g.gate(tail, center) == nodes[i]["gate"]
            for t in range(3):
                yield (
                    "frames",
                    dict(
                        **meta,
                        run=run,
                        node=k,
                        role=role,
                        segment=i,
                        step=96 + t * 32,
                        gate=nodes[i]["gate"],
                        match_B=int(match[t]),
                        rms_A_nm=radius[t],
                        rms_B_nm=err[t],
                        rms_center_nm=rms(tail[t], center),
                        contact_changes=changes[t],
                        retained=retained[t],
                        legal=int(legal[t]),
                        other_nodes=x["other_nodes"],
                    ),
                )


def review(dest):
    dest.mkdir(parents=True)
    ledgers = {"frames": [], "pairs": []}
    for split, p, m, folder in batches():
        if split == "development":
            continue
        rows = read(folder / "scores/validation.csv")
        chosen = [x for x in rows if x["tail_match"] == "1" or x["status"] == "control_alert"]
        meta = dict(split=split, panel=p, method=m)
        rounds = group(read(folder / "rounds.csv"), "run")
        for (run,), records in group(chosen, "run").items():
            for name, row in detail(meta, run, folder, rounds[(run,)], records):
                ledgers[name].append(row)
    for name, rows in ledgers.items():
        with (dest / (name + ".csv")).open("x", newline="") as f:
            w = csv.DictWriter(f, list(rows[0]), lineterminator="\n")
            w.writeheader()
            w.writerows(rows)


if __name__ == "__main__":
    review(Path(sys.argv[1]) if len(sys.argv) > 1 else D / "review")
