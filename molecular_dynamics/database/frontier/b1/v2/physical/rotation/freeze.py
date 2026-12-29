"""Explicit rotations, common to every arm and frame."""

import hashlib
import json
from datetime import datetime
from pathlib import Path

import numpy as np

rotations = []
for seed in range(731201, 731209):
    r, _ = np.linalg.qr(np.random.default_rng(seed).normal(size=(3, 3)))
    r[:, 0] *= np.linalg.det(r)
    rotations.append(dict(seed=seed, matrix=r.tolist()))
path = Path(__file__).resolve().with_name("frozen.json")
with path.open("x") as f:
    json.dump(
        dict(
            stamp=datetime.now().astimezone().isoformat(),
            rotations=rotations,
            reference="original q by arm of 12 frames",
            rigid="(x - frame center) @ rotation + frame center; float32",
            batch="original and each of 8 rotations, 12-frame arm "
            "vs contiguous batch of 288 frames",
            control="freeze original SASA on the rotated coordinates "
            "to isolate grid and arithmetic",
            outcomes=["uninterrupted", "both_stayed", "terminal_core", "both_terminal_core"],
        ),
        f,
        indent=2,
    )
    f.write("\n")
with path.with_suffix(".sha256").open("x") as f:
    f.write(hashlib.sha256(path.read_bytes()).hexdigest() + "  frozen.json\n")
