"""Shared archive format. Producer code does not import scorers."""

import csv
import hashlib
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
INT = HERE.parents[1] / "internal"
sys.path.insert(0, str(INT))
DESIGN = json.loads((HERE / "design.json").read_text())


def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def stamp(obj, path):
    with path.open("x") as stream:
        json.dump(obj, stream, indent=2, allow_nan=False)
        stream.write("\n")


def read(path):
    return json.loads(path.read_text())


def table(path, rows):
    with path.open("x", newline="") as stream:
        writer = csv.DictWriter(
            stream, fieldnames=list(dict.fromkeys(k for r in rows for k in r)), lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(rows)


def runs(out, pools=None):
    for pool in pools or DESIGN["pools"]:
        for idx, seed in enumerate(DESIGN["seeds"]):
            for n in DESIGN["domains"][:: 1 - 2 * idx]:
                yield out / f"{n}_{seed}_{pool}", dict(domain=n, seed=seed, pool=pool)


def check(path):
    for f, value in read(path).items():
        if digest(path.parent / f) != value:
            raise ValueError(f"Changed after freeze: {f}")
