"""Offline audit of the B2 archive. Run with the analysis interpreter."""

import argparse
import csv
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import pyarrow.parquet as pq
from common import DESIGN as D
from common import HERE, INT, check, digest, read, runs
from diagnostic import diagnose
from evaluate_b2 import evaluate
from transfer_b2 import transfer
from validate_b2 import budgets, follow, rows

ARCHIVE = HERE / "results" / D["id"]


def check_inputs(root):
    with (INT.parent / "selection_replay/coverage.csv").open() as f:
        greedy = {r["domain"]: r for r in csv.DictReader(f)}
    with (INT / "results/allocation.csv").open() as f:
        allocation = list(csv.DictReader(f))
    with np.load(INT / "results/pools.npz") as pools:
        for folder, tag in runs(root):
            picks = read(folder / "picks.json")
            info, selected = picks["info"], picks["selected"]
            valid = [r["eligible"] for r in info]
            assert len(info) == D["size"] and all(i == r["id"] for i, r in enumerate(info))
            assert sorted({r["id"] for r in selected}) == read(folder / "physical.json")["ids"]
            keys = {}
            for policy, (r, e) in D["policies"].items():
                block = [q for q in selected if q["policy"] == policy]
                keys[policy] = [s["id"] for s in block]
                assert len(set(keys[policy])) == len(block) == r + e
                assert all(valid[i] for i in keys[policy])
                assert [t["role"] for t in block] == ["R"] * r + ["E"] * e
                assert keys[policy][:r] == keys["8R"][:r]
                assert sum(s["steps"] for s in block) == D["steps_total"]
            n, seed = tag["domain"], tag["seed"]
            with np.load(folder / "pool.npz") as p:
                np.testing.assert_array_equal(p["xyz"][:, p["ca"]], p["ca_xyz"])
                if tag["pool"] == "cross":
                    k = f"{n}_cross_{seed}"
                    np.testing.assert_array_equal(p["ca_xyz"], pools[k])
                    np.testing.assert_array_equal(valid, pools[k + "_eligible"])
                    assert keys["8R"] == [
                        int(r["proposal"])
                        for r in allocation
                        if r["domain"] == n
                        and r["op"].startswith("cross")
                        and int(r["seed"]) == seed
                    ]
                    assert keys["8E"] == list(map(int, greedy[n][f"ids_{seed}_zero_based"].split()))
                else:
                    assert {i["method"] for i in info} == {
                        "local",
                        "crossing",
                        "random",
                        "hinge",
                        "modal",
                        "multiscale",
                    }


def audit(root, archive=False):
    if archive:
        for line in (HERE / "SHA256SUMS").read_text().splitlines():
            expected, rel = line.split("  ", 1)
            if digest(HERE / rel) != expected:
                raise ValueError("Mismatch: " + rel)
    for pool in D["pools"]:
        for part in ("lock", "physical"):
            check(root / f"{pool}.{part}.json")
    check(root / "challenge/locked.json")
    check_inputs(root)
    selected = rows(root, "selections")
    assert len(selected) == 800
    events = rows(root, "paths") + rows(root, "restarts")
    assert len({int(r["velocity_seed"]) for r in events}) == len(events)
    assert all(not r["error"] and float(r["max_constraint_nm"]) < 1.0e-5 for r in events)
    expected = {
        (r["domain"], r["pool"], int(r["seed"]), int(r["id"]))
        for r in selected
        if int(r["kept_group"]) and int(r["steps"]) == 100
    }
    plan = read(root / "challenge/plan.json")
    assert expected == {(r["domain"], r["pool"], r["seed"], r["id"]) for r in plan["branches"]}
    assert len(rows(root, "restarts")) == len(expected) * 2
    assert len(rows(root, "rejections")) + len(rows(root, "paths")) == 1280
    for r in rows(root, "review"):
        for key in ("data_path", "replica_1", "replica_2", "topology"):
            assert (root / r[key]).is_file()
    if archive:
        assert len(events) == 337 and sum(int(r["steps"]) for r in events) == 72200
        assert len(rows(root, "review")) == 17
        assert len(rows(root, "accuracy")) == 720
        assert not any(int(r["pass_all"]) for r in rows(root, "accuracy") if r["stage"] == "md")
    print(len(events), "trajectories, locked sources, policies and official replay match")
    with TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        evaluate(root, tmp)
        budgets(root, tmp)
        follow(root, tmp)
        diagnose(root, tmp)
        transfer(root, tmp)
        for p in tmp.glob("*.csv"):
            if p.read_bytes() != (root / p.name).read_bytes():
                raise ValueError("Score changed: " + p.name)
        for p in tmp.glob("*.parquet"):
            assert pq.read_table(p).equals(pq.read_table(root / p.name)), p.name
        print("Verified", len(list(tmp.glob("*.csv"))), "score tables and both Parquet exports.")


if __name__ == "__main__":
    args = argparse.ArgumentParser()
    args.add_argument("root", nargs="?", type=Path)
    opts = args.parse_args()
    audit(opts.root or ARCHIVE, opts.root is None)
