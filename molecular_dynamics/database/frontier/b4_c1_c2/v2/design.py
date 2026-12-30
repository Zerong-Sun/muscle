"""Villin-002. Shared C5 inputs and a random, positive-support continuation design."""

import csv
import hashlib
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
BASE = HERE.parents[1] / "c5/v1"
RAW = BASE / "replication/results/2026-12-29/C5-water-002"
FROZEN = BASE / "physical/results/2026-12-29/C5-physical-001/freeze.json"
ROOT = 2026123057
RADIUS = 0.03627127719096826
SEAL = "bfdd42b853e58b7427a93f8395d9b5c1cea308d859a0ecf49c27370e2951356a"
ORDER = (("direct", 0), ("screen", 0), ("screen", 1), ("direct", 1))


def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def read(p):
    return json.loads(p.read_text())


def dump(p, d):
    with p.open("x") as fp:
        json.dump(d, fp, indent=2, ensure_ascii=False, allow_nan=False)
        fp.write("\n")


def rows(p):
    with p.open() as f:
        return list(csv.DictReader(f))


def table(p, data):
    with p.open("x", newline="") as f:
        out = csv.DictWriter(f, list(data[0]), lineterminator="\n")
        out.writeheader()
        out.writerows(data)


def velocity_seed(block, draw):
    return int(np.random.SeedSequence([ROOT, 1, block, draw]).generate_state(1)[0])


def select(progress, block, water):
    if progress.shape != (4, 4) or not np.isfinite(progress).all():
        raise ValueError("invalid prefix")
    hit = progress >= RADIUS * 0.65
    first = np.where(hit.any(1), hit.argmax(1) + 1, 5)
    order = np.lexsort((np.arange(4), -progress.max(1), first))
    rng = np.random.default_rng([ROOT, 2, block, water])
    idx = rng.integers(1, 4)
    weights = np.zeros(4, int)
    weights[order[0]], weights[order[idx]] = 1, 3
    return weights


def validate(reference=False):
    if digest(HERE / "PROTOCOL.md") != (HERE / "protocol.sha256").read_text().split()[0]:
        raise ValueError("protocol changed")
    if digest(RAW / "sealed.json") != SEAL or read(FROZEN)["radius_nm"] != RADIUS:
        raise ValueError("C5 manifest or radius mismatch")
    targets = ["models.json", "start.npz", "baths.npz", "runs.csv", "freeze.json"]
    if reference:
        targets += ["frames.npz"]
    for name in targets:
        if digest(RAW / name) != read(RAW / "sealed.json")["sha256"][name]:
            raise ValueError(name)
    seeds = {velocity_seed(b, d) for b in range(24, 72) for d in range(4)}
    if len(seeds) != 192 or seeds & {int(r["seed"]) for r in rows(RAW / "runs.csv")}:
        raise ValueError("seed collision")
