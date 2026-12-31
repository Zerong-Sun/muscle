"""Shared V7 input contract."""

import hashlib
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
D = HERE.parents[1]
B = D / "b1/v1"
CODE = "1kwgA03"
DATA = D / "internal/data"
INPUT = B / "inputs/1kwgA03.npz"
STATES = B / "results/2026-12-29/03-md/states.json"
SEED = 307331
SHA = "f2c684f338d97aa4568ce425e301fdef29186cffeb7c208c5b57e76c890b796d"


def digest(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def read(p):
    return json.loads(Path(p).read_text())


def dump(p, x):
    with Path(p).open("x") as f:
        json.dump(x, f, indent=2, allow_nan=False)


def model():
    return next(row["model"] for row in read(STATES)["cases"] if row["case"] == CODE + "_320K")


def orient(x, y):
    a = x[..., ca, :].mean(-2, keepdims=True)
    b = y[..., ca, :].mean(-2, keepdims=True)
    u, _, v = np.linalg.svd((x[..., ca, :] - a).swapaxes(-1, -2) @ (y[..., ca, :] - b))
    u[..., :, -1] *= np.linalg.det(u @ v)[..., None]
    return (x - a) @ (u @ v) + b


lines = [l for l in (DATA / (CODE + ".pdb")).read_text().splitlines() if l.startswith("ATOM")]
ca = np.array([i for i, l in enumerate(lines) if l[12:16].strip() == "CA"])
heavy = np.array([i for i, l in enumerate(lines) if l[76:78].strip() != "H"])
