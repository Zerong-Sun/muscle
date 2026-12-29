"""Common paths and locked experiment specification."""

import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
V1 = HERE.parent / "v1"
sys.path.insert(0, str(V1))
from common import DESIGN, INT, check, digest, read, stamp, table  # noqa: E402

P = read(HERE / "protocol.json")
INPUT = V1 / "results" / P["source"]
RESULT = HERE / "results" / P["name"]
__all__ = [
    "DESIGN",
    "P",
    "V1",
    "INT",
    "HERE",
    "INPUT",
    "RESULT",
    "check",
    "digest",
    "read",
    "stamp",
    "table",
    "combinations",
]


def combinations():
    for j, seed in enumerate(DESIGN["seeds"]):
        for n in DESIGN["domains"][:: 1 - 2 * j]:
            yield n, seed
