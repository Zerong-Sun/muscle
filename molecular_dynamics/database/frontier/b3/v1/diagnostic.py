"""Post-freeze loss analysis. Does not return a new prediction."""

import importlib
import json
import sys
from collections import Counter
from pathlib import Path

from readback import decode, read, verify
from search import HERE, table


def analyze(run, panel, out):
    receipt = json.loads((run / "scores/audit.json").read_text())["receipt"]
    stages = verify(run, panel / "public", receipt)
    judge = importlib.import_module(panel.name + ".judge").judge
    losses, summary = [], []
    for job, rounds in stages.items():
        a, xyz, nodes, *_ = decode(run, panel / "public", rounds)
        kind, ok, err = judge(rounds[0]["case"], xyz.reshape(-1, *a.shape))
        hit = ok.reshape(xyz.shape[:2]) & (kind == "positive")
        errors = err.reshape(xyz.shape[:2])
        attached = {n["parent"] for n in nodes if n["source"] == "challenge"}
        ctr = Counter()
        for n in nodes:
            k = n["id"]
            if k % 8 >= 4:
                continue
            ctr[n["gate"]] += 1
            if n["parent"] >= 0:
                ctr["advance" if n["delta_A"] > 0 else "retreat"] += 1
            if hit[k].any():
                losses.append(
                    dict(
                        run=job,
                        node=k,
                        root=n["root"],
                        source=n["source"],
                        hit_frames=int(hit[k].sum()),
                        best_nm=errors[k].min(),
                        hit_last3=int(hit[k, -3:].all()),
                        exit_nm=n["radius"],
                        gate=n["gate"],
                        nominated=int(k in attached),
                    )
                )
        summary.append(
            dict(
                run=job,
                **{
                    k: ctr[k]
                    for k in (
                        "pass",
                        "geometry",
                        "loss",
                        "repeat",
                        "near_A",
                        "contacts",
                        "drift",
                        "advance",
                        "retreat",
                    )
                },
            )
        )
    out.mkdir(parents=True, exist_ok=False)
    table(out / "segments.csv", summary)
    if losses:
        table(out / "geometric.csv", losses)
    groups = []
    rows = read(run / "scores/discoveries.csv")
    for kind in sorted({r["kind"] for r in rows}):
        for arm in sorted({r["arm"] for r in rows}):
            group = [r for r in rows if r["kind"] == kind and r["arm"] == arm]
            keys = (
                "raw_n",
                "raw_match",
                "valid_raw_match",
                "selected_match",
                "geometric_frames",
                "geometric_tails",
                "eligible",
                "nominated",
                "nominated_match",
                "passed_launches",
                "both_pass",
                "rejected",
                "independent_repeat",
                "unassigned",
                "confirmed",
                "alert",
            )
            totals = {k: sum(int(r[k]) for r in group) if group[0][k] else None for k in keys}
            groups.append(
                dict(
                    kind=kind,
                    arm=arm,
                    runs=len(group),
                    **totals,
                    hit_runs=sum(int(r["geometric_frames"]) > 0 for r in group),
                    total_cpu_s=sum(float(r["cpu_s"]) for r in group),
                    total_wall_s=sum(float(r["wall_s"]) for r in group),
                )
            )
    table(out / "by_group.csv", groups)


if __name__ == "__main__":
    analyze(Path(sys.argv[1]), HERE / sys.argv[2], Path(sys.argv[3]))
