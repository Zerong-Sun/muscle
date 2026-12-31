"""Shared paths and deterministic tables. Run with assertions enabled."""

import csv
import hashlib
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
OUT = Path(sys.argv[1])
OUT.mkdir(parents=True, exist_ok=True)
if not __debug__:
    raise RuntimeError("Assertions required")


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load(path):
    return json.loads(path.read_text())


def read(path):
    with path.open() as fp:
        return list(csv.DictReader(fp))


def save(name, rows):
    with (OUT / (name + ".csv")).open("x", newline="") as fp:
        writer = csv.DictWriter(fp, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    print(name, len(rows))
