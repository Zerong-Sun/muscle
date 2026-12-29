"""Build B3's combined ledger. Keep panel IDs and never pool accuracy across panels."""

import json
import sys
from collections import defaultdict
from pathlib import Path

from readback import read
from search import HERE, table

ROOT = HERE / "results/2026-12-29"
PANELS = {"r01": "panel", "r02": "replication", "r03": "midrange"}


def aggregate(out):
    discoveries, budgets, transfer, usage, losses = [], defaultdict(list), [], [], []
    for rid in PANELS:
        run = ROOT / rid
        f = json.loads((run / "freeze.json").read_text())
        audit = json.loads((run / "scores/audit.json").read_text())
        costs = read(run / "costs.csv")
        cases = read(run / "scores/discoveries.csv")
        by_id = {c["run"]: c for c in costs}
        for row in cases:
            cost = by_id[row["run"]]
            assert float(row["cpu_s"]) == float(cost["cpu_s"])
            discoveries.append(dict(panel=rid, **row, bytes=cost["bytes"]))
        for b in read(run / "scores/budget.csv"):
            budgets[rid, b["arm"], b["kind"], b["basis"], b["limit"]].append(b)
        for row in read(run / "diagnostic/by_group.csv"):
            losses.append(dict(panel=rid, **row))
        validation = read(run / "scores/validation.csv")
        for key in ("valid_population", "valid_time", "valid_force"):
            assert all(r[key] == "False" for r in validation)
        for case in sorted({c["case"] for c in cases}):
            rows = [r for r in validation if r["case"] == case]
            passed = sum(int(r["both"]) for r in rows)
            transfer.append(
                dict(
                    panel=rid,
                    case=case,
                    nominated=len(rows),
                    both_pass=passed,
                    confirmed=sum(r["status"] == "confirmed" for r in rows),
                    status="review_only" if passed else "no_candidate",
                    valid_population=False,
                    valid_time=False,
                    valid_force=False,
                    reason="reduced_units_no_physical_clock",
                )
            )
        extended = (
            read(run / "extended/costs.csv") if (run / "extended/costs.csv").is_file() else []
        )
        results = read(run / "extended/challenge.csv") if extended else []
        usage.append(
            dict(
                panel=rid,
                runs=len(cases),
                total_steps=sum(int(c["steps"]) for c in costs),
                predictions_bytes=sum(int(c["bytes"]) for c in costs),
                cpu_core_s=sum(float(c["cpu_s"]) for c in costs),
                wall_s=f["wall_s"],
                setup_s=f["compile_setup_wall_s"],
                score_wall_s=audit["wall_s"],
                score_cpu_s=audit["cpu_s"],
                extra_launches=len(extended),
                extra_cpu_s=sum(float(c["cpu_s"]) for c in extended),
                extra_wall_s=sum(float(c["wall_s"]) for c in extended),
                pass_160=sum(r["steps"] == "160" and r["gate"] == "pass" for r in results),
                pass_1600=sum(r["steps"] == "1600" and r["gate"] == "pass" for r in results),
            )
        )
    curves = []
    for (panel, arm, kind, basis, limit), rows in sorted(budgets.items()):
        curves.append(
            dict(
                panel=panel,
                arm=arm,
                kind=kind,
                basis=basis,
                limit=limit,
                runs=len(rows),
                complete=sum(int(r["rounds"]) == 4 for r in rows),
                no_round=sum(int(r["rounds"]) == 0 for r in rows),
                **{
                    k: sum(int(r[k]) for r in rows) if rows[0][k] else None
                    for k in ("nominations", "both_pass", "confirmed", "alert")
                },
            )
        )
    out.mkdir(exist_ok=False)
    for name, rows in [
        ("discoveries", discoveries),
        ("budget", curves),
        ("handoff", transfer),
        ("costs", usage),
        ("stages", losses),
    ]:
        table(out / (name + ".csv"), rows)


if __name__ == "__main__":
    aggregate(Path(sys.argv[1]))
