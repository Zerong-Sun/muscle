"""Summarize complete runs, unique candidate pools and terminal contact persistence."""

from pathlib import Path
import json, sys
from catalog import table, write, HERE
from run import RESULT


def total(rows, keys):
    return {k: sum(int(r[k]) for r in rows) for k in keys.split()}


def summarize(folder):
    cases, contacts, coverage, budget = [
        table(folder / (s + ".csv")) for s in ("cases", "contacts", "coverage", "budget")
    ]
    assert len(cases) == len(contacts)
    groups = sorted({(r["panel"], r["method"], r["kind"]) for r in cases})
    for part, method, kind in groups:

        def group(rows):
            return [
                r
                for r in rows
                if r["panel"] == part and r["method"] == method and r.get("kind", kind) == kind
            ]

        trial = group(cases)
        ids = {r["case"] for r in trial}
        cumulative = total(
            trial,
            "runs steps geometric_frames geometric_tails nominated nominated_match both_pass rejected unassigned confirmed alert no_nomination",
        )
        ct = total(
            group(contacts),
            "launches start3 tail3 shared3 kept3 gate initial_pairs kept_pairs target_initial target_kept target_kept3 open_target close_target open_all close_all",
        )
        unique = {}
        if kind == "positive":
            for scope in ("raw", "selected", "exploration"):
                pooled = total(
                    [x for x in group(coverage) if x["scope"] == scope], "n radius closer match"
                )
                unique.update({scope + "_" + k: v for k, v in pooled.items()})
        else:
            for scope in ("raw", "selected", "exploration"):
                unique.update({scope + "_" + k: "" for k in ("n", "radius", "closer", "match")})
        unique["valid_match"] = (
            sum(int(r["valid_match"]) for r in group(coverage) if r["scope"] == "raw")
            if kind == "positive"
            else ""
        )
        assert ct["target_kept"] == ct["open_target"] + ct["close_target"]
        common = [
            r
            for r in group(budget)
            if r["case"] in ids and r["basis"] == "cpu_s" and float(r["limit"]) == 0.5
        ]
        yield dict(
            panel=part,
            method=method,
            kind=kind,
            cases=len(ids),
            **cumulative,
            **ct,
            **unique,
            cpu_s=round(sum(float(r["cpu_s"]) for r in trial), 6),
            rounds_at_half_s=sum(int(x["rounds"]) for x in common),
        )


def costs():
    for p in sorted(RESULT.glob("*/*/freeze.json")):
        batch = p.parent.parent.name
        rows = table(p.parent / "costs.csv")
        yield dict(
            batch=batch,
            method=p.parent.name,
            runs=len(rows),
            steps=sum(int(r["steps"]) for r in rows),
            cpu_s=round(sum(float(r["cpu_s"]) for r in rows), 6),
            wall_s=json.loads(p.read_text())["wall_s"],
        )


if __name__ == "__main__":
    folder = Path(sys.argv[1])
    write(folder / "summary.csv", list(summarize(folder)))
    write(folder / "costs.csv", list(costs()))
