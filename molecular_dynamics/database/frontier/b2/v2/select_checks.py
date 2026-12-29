"""Score original prefixes without touching reference trajectories."""

from hashlib import sha256

import numpy as np
from setup_b2 import DESIGN, INPUT, V1, combinations, read

# isort: split
from survival import track


def sample(frames, steps):
    end, rem = divmod(steps, DESIGN["sample_stride"])
    stride, extra = divmod(end, DESIGN["frames_per_slot"])
    if rem or extra or stride < 1 or end > len(frames):
        raise ValueError("Invalid prefix")
    return frames[stride - 1 : end : stride]


def load_panel(root, n, s):
    folder = root / f"{n}_{s}_paired"
    parent = INPUT / f"{n}_{s}_mixed"
    with np.load(V1 / "inputs" / f"{n}.npz") as data:
        ca = data["ca"]
        base = data["x0"][ca]
    with np.load(parent / "pool.npz") as data:
        gaps = data["gaps"]
    with np.load(folder / "pool.npz") as data:
        raw = data["xyz"][:, ca]
    paths = {}
    for i in read(folder / "physical.json")["ids"]:
        with np.load(folder / f"md_{i:02d}.npz") as data:
            paths[i] = (
                data["placed"][ca],
                data["ca_xyz"],
                sha256(data["placed"].tobytes()).hexdigest(),
            )
    return base, raw, gaps, paths


def selections(root):
    result = []
    for n, s in combinations():
        base, raw, gaps, paths = load_panel(root, n, s)
        folder = root / f"{n}_{s}_paired"
        info = read(INPUT / f"{n}_{s}_mixed" / "picks.json")["info"]
        updated = read(root / f"{n}_{s}" / "scaled.json")["updated"]
        for r in read(folder / "picks.json")["selected"]:
            i = r["id"]
            placed, frames, h = paths[i]
            final = sample(frames, r["steps"])
            gates = track(base, raw[i], placed, final, gaps, gaps, DESIGN["margin_nm"])
            keys = (
                "raw_group",
                "prepared_group",
                "kept_group",
                "internal_kept_ids",
                "large_kept_group",
                "both",
                "loss",
            )
            result.append(
                dict(
                    domain=n,
                    pool="paired",
                    seed=s,
                    **r,
                    method=info[i]["method"],
                    adjusted=int(i in updated),
                    placed_sha256=h,
                    **{k: gates[k] for k in keys},
                )
            )
    return result
