"""Verify immutable run contents and recover A-only nominations before scoring."""

import csv
import json
from collections import defaultdict
from pathlib import Path

import numpy as np
from model import WIDTH, rms
from policy import ARMS, ROUNDS, SEEDS
from search import FILES, HERE, digest


def read(path):
    with Path(path).open(newline="") as f:
        return list(csv.DictReader(f))


def verify(run, inputs, expected):
    if digest(run / "freeze.json") != expected:
        raise ValueError("unrecognized freeze receipt")
    lock = json.loads((run / "freeze.json").read_text())
    if lock["code"] != {n: digest(HERE / n) for n in FILES}:
        raise ValueError("changed search code")
    if lock["inputs"] != {p.name: digest(p) for p in inputs.glob("*.npy")}:
        raise ValueError("changed public inputs")
    for name in ("costs.csv", "rounds.csv", "segments.csv"):
        if lock["tables"][name] != digest(run / name):
            raise ValueError("changed ledger")
    stages = defaultdict(list)
    for row in read(run / "rounds.csv"):
        if (
            row["path"] != f"{row['run']}_{row['round']}.npz"
            or Path(row["path"]).name != row["path"]
        ):
            raise ValueError("bad prediction name")
        if digest(run / "predictions" / row["path"]) != row["sha256"]:
            raise ValueError("changed prediction")
        stages[row["run"]].append(row)
    target = {f"{Path(k).stem}_{s}_{a}" for k in lock["inputs"] for s in SEEDS for a in ARMS}
    if set(stages) != target or any(
        [int(h["round"]) for h in hits] != list(range(1, ROUNDS + 1)) for hits in stages.values()
    ):
        raise ValueError("incomplete panel")
    return stages


def decode(run, inputs, rounds):
    a = np.load(inputs / (rounds[0]["case"] + ".npy"))
    traces, nodes = [], []
    for h in rounds:
        with np.load(run / "predictions" / h["path"], allow_pickle=False) as data:
            if not nodes:
                pool, chosen, feats = data["pool"], data["selected"], data["feats"]
            nodes.extend(json.loads(str(data["nodes"])))
            traces.append(a + data["traces"] / 10000.0)
    return a, np.concatenate(traces), nodes, pool, chosen, feats


def nominations(nodes, traces):
    """Another root must independently satisfy the gate around the same center."""
    launch = defaultdict(list)
    origins = []
    for i, n in enumerate(nodes):
        if n["id"] != i:
            raise ValueError("broken order")
        if i % 8 < 4:
            if n["parent"] >= 0 and (
                n["parent"] >= i // 8 * 8 or n["root"] != nodes[n["parent"]]["root"]
            ):
                raise ValueError("broken ancestry")
            if n["gate"] == "pass":
                origins.append(i)
        elif n["source"] == "challenge":
            launch[n["parent"]].append(i)
    for k, pair in launch.items():
        if (
            k not in origins
            or len(pair) != 2
            or any(j // 8 != k // 8 or nodes[j]["root"] != nodes[k]["root"] for j in pair)
        ):
            raise ValueError("challenge disconnected from candidate")
        others = [
            j
            for j in origins
            if nodes[j]["root"] != nodes[k]["root"]
            and rms(traces[j, -3:], traces[k, -1]).max() <= WIDTH
        ]
        yield k, pair, others
