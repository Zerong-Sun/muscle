"""Check the frozen CPU pair-list ledger with only the Python standard library."""

import csv
from hashlib import sha256
from itertools import product
import json
from math import fsum
from pathlib import Path


HERE = Path(__file__).resolve().parent
ARCHIVE = HERE / "results/2026-12-29/E1/N01"


def load(name):
    with (ARCHIVE / (name+".csv")).open() as f:
        return list(csv.DictReader(f))


def main():
    if not __debug__:
        raise RuntimeError("assertions must be enabled")
    meta = json.loads((ARCHIVE / "run.json").read_text())
    for name in ("audit.py", "audit.cpp"):
        assert sha256((HERE/name).read_bytes()).hexdigest() == meta["source_sha256"][name]
    cases = [("villin", "101"), *product(("villin", "water"), ("202", "303", "404"))]
    arms = ("v13", "mean2", "mean2.25", "mean1.25")
    runs = [(c, seed, q) for c, seed in cases for q in ("1.0", "0.7")]
    inputs, costs, steps, summary = map(load, ("inputs", "costs", "steps", "summary"))
    assert [(r["case"], r["seed"]) for r in inputs] == cases
    assert len({r["xyz_sha256"] for r in inputs}) == len(cases)
    assert (len(costs), len(steps), len(summary)) == (14, 672, 56)
    assert 0 < sum(float(r[k]) for r in costs for k in ("setup_s", "coordinates_s", "replay_s")) <= meta["wall_s"]
    for i, run in enumerate(runs):
        n = int(inputs[i//2]["n"])
        assert n == (8867 if run[0] == "villin" else 2685)
        keys = ("case", "seed", "q_nm")
        batch = [r for r in steps if tuple(r[k] for k in keys) == run]
        cost = costs[i]
        assert tuple(cost[k] for k in keys) == run
        assert len(batch) == 48
        for t in range(1, 13):
            frame = [r for r in batch if int(r["step"]) == t]
            assert {r["arm"] for r in frame} == set(arms)
            assert len({(r["hits"], r["oracle_s"]) for r in frame}) == 1
            for r in frame:
                e = int(r["overflow_atoms"])
                assert int(r["extra"]) == e*(2*n-e-1)//2 and r["misses"] == "0"
                assert 0 <= int(r["unguarded_misses"]) <= int(r["extra"])
                assert int(r["hits"]) <= int(r["base"]) + int(r["extra"])
        oracle = fsum(float(r["oracle_s"]) for r in batch if r["arm"] == "v13")
        assert oracle == float(cost["oracle_s"])
        assert oracle + sum(float(r[k]) for r in batch for k in ("build_s", "main_s", "extra_s")) <= float(cost["replay_s"])
        for j, arm in enumerate(arms):
            row = summary[i*len(arms)+j]
            assert tuple(row[k] for k in keys) == run and row["arm"] == arm
            group = [r for r in batch if r["arm"] == arm]
            for k in ("hits", "base", "overflow_atoms", "extra", "unguarded_misses", "misses"):
                assert sum(int(r[k]) for r in group) == int(row[k])
            total = int(row["base"]) + int(row["extra"])
            assert total == int(row["total"])
            if arm == "v13":
                baseline = total
            assert round(100*(1-total/baseline), 4) == float(row["saving_pct"])
    assert any(int(r["unguarded_misses"]) > 0 for r in steps if r["arm"] == "mean1.25")
    print("N01 verified 7 inputs, 14 runs, 672 steps and 56 summaries.")


if __name__ == "__main__":
    main()
