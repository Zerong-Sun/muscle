"""Shared paths and public experiment settings with no hidden parameters."""

import csv
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ARCHIVE = HERE / "results/2026-12-29/c3-003"
sys.path.insert(0, str(HERE.parent / "v2"))

from design import LIMITS  # noqa: E402

from archive import save_json, sha, table, timer  # noqa: E402, F401

AGES = (0, 1, 3, 8)
MIN_OBS = 20
VERSION = "c3.3"
THRESHOLDS = LIMITS.copy()
CONDITIONAL = dict(exit=0.060, survival=0.080, cif=0.060, tail=0.050)


def read(path):
    return json.loads(path.read_text())


def rows(path):
    with path.open() as stream:
        return list(csv.DictReader(stream))


def checksum(root, files):
    return {str(p.relative_to(root)): sha(p) for p in sorted(files)}


def verify_files(root, expected):
    for name, key in expected.items():
        if sha(root / name) != key:
            raise ValueError(f"altered {name}")
