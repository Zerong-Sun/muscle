"""Check recorded artifacts, then optionally recompute all panels in a temporary tree."""

import argparse
import csv
import json
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

import guard
import run_ci
from run_ci import BASE, digest

ROOT = BASE / "results/2026-12-29"
D, T, G = ROOT / "I01-dev", ROOT / "I02-test", ROOT / "I03-guard"


def read(p):
    return json.loads(p.read_text())


def rows(p):
    with p.open() as f:
        return list(csv.DictReader(f))


def require(flag, key):
    if not flag:
        raise ValueError(key)


def audit():
    for folder in (T, G):
        for filename, h in read(folder / "audit.json")["files"].items():
            require(digest(folder / filename) == h, filename)
    require(digest(D / "development.jsonl") == read(D / "lock.json")["development"], "dev data")
    for rel, h in read(D / "lock.json")["versions"].items():
        candidate = D / (Path(rel).name + ".txt")
        p = candidate if candidate.is_file() else BASE.parents[1] / rel
        if rel.startswith("v1/"):
            p = BASE.parents[1] / rel
        require(digest(p) == h, p)
    require(read(T / "lock.json")["versions"] == run_ci.versions(), "protocol")
    require(read(G / "lock.json")["guard"] == digest(BASE / "guard.py"), "guard code")
    require(read(G / "audit.json")["md_source"] == digest(guard.MD / "freeze.json"), "md source")
    main = rows(T / "panels.csv")
    require(len(main) == 8 and sum(x["passes"] == "True" for x in main) == 5, "panel gates")
    require(sum(int(x["n"]) for x in main) == 3200, "main sample count")
    costs = [r for folder in (T, G) for r in rows(folder / "costs.csv") if r["seed"]]
    require(len({r["seed"] for r in costs}) == len(costs) == 5312, "seed uniqueness")
    tests = rows(G / "predictions.csv")
    require(len(tests) == 1600, "guard sample count")
    for case in rows(G / "summary.csv"):
        subset = [r for r in tests if r["group"] == case["group"]]
        require(len(subset) == 200, case["group"])
        for field in ("primary", "retained"):
            require(sum(r[field] == "True" for r in subset) == int(case[field]), field)
    md = rows(G / "md.csv")
    require(len(md) == 25 and all(r["retained"] == "False" for r in md), "protein audit")
    print("Audit OK: 512 development, 3200 test, 1600 independent guard panels, 25 MD groups")


def replay():
    with tempfile.TemporaryDirectory() as work:
        tmp = Path(work)
        original = tmp / "v2/intervals"
        original.mkdir(parents=True)
        (tmp / "v1").mkdir()
        for rel in read(D / "lock.json")["versions"]:
            src = D / (Path(rel).name + ".txt")
            if not src.exists() or rel.startswith("v1/"):
                src = BASE.parents[1] / rel
            shutil.copyfile(src, tmp / rel)
        subprocess.run(
            [sys.executable, "-B", original / "run_ci.py", "--dev", tmp / D.name], check=True
        )
        run_ci.generate(tmp / T.name)
        guard.create(tmp / G.name)
        for folder, files in (
            (D, ["lock.json", "development.csv", "development.jsonl"]),
            (
                T,
                [
                    "lock.json",
                    "development.csv",
                    "freeze.json",
                    "test.jsonl",
                    "panels.csv",
                    "states.csv",
                ],
            ),
            (G, ["predictions.csv", "md.csv", "summary.csv"]),
        ):
            for f in files:
                require(digest(folder / f) == digest(tmp / folder.name / f), f)
    print("Replay OK: all predictions, keys, per-scenario tables and MD diagnostics reproduced")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--replay", action="store_true")
    audit()
    if parser.parse_args().replay:
        replay()
