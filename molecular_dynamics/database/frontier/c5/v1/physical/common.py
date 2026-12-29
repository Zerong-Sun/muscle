"""Fixed C5 data contracts and numerical observables. No MD engine needed for replay."""

import csv
import hashlib
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
CFG = json.loads((HERE / "design.json").read_text())
DATA = HERE.parents[4] / "data/v1"
PROTEIN, WATER, TOTAL = 582, 584, 8867
ARMS = ("water0", "water1", "ion0", "ion1")
END = round(max(CFG["windows_ps"]) / CFG["step_ps"])
STRIDE = CFG["sample_steps"]


def digest(f):
    return hashlib.sha256(f.read_bytes()).hexdigest()


def fingerprint(x):
    return hashlib.sha256(np.ascontiguousarray(x).tobytes()).hexdigest()


def dump(f, data):
    with f.open("x") as out:
        json.dump(data, out, indent=2, ensure_ascii=False, allow_nan=False)
        out.write("\n")


def read(f):
    return json.loads(f.read_text())


def table(f, rows):
    with f.open("x", newline="") as out:
        w = csv.DictWriter(out, list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def ca_index():
    rows = (DATA / "warm.gro").read_text().splitlines()[2 : 2 + PROTEIN]
    ca = np.array([k for k, r in enumerate(rows) if r[10:15].strip() == "CA"])
    if len(ca) != 35:
        raise ValueError("Villin CA count changed")
    return ca


def aligned_rmsd(x, ref):
    """Unweighted C-alpha RMSD in nm. Exclude reflections."""
    a = x.astype(float) - x.astype(float).mean(axis=-2, keepdims=True)
    b = ref - ref.mean(axis=0)
    u, _, vt = np.linalg.svd(a.swapaxes(-1, -2) @ b)
    u[..., :, -1] *= np.linalg.det(u @ vt)[..., None]
    return np.sqrt(np.mean(np.sum((a @ u @ vt - b) ** 2, axis=-1), axis=-1))


def output_digest(out, files):
    return {f: digest(out / f) for f in files}


def seed(stage, block, draw):
    return int(np.random.SeedSequence([CFG["root_seed"], stage, block, draw]).generate_state(1)[0])
