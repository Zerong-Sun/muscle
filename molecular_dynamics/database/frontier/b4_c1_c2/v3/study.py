"""V3 endpoint events and the conditional proposal, independent of the MD engine."""

import sys
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[4]))
from molecular_dynamics.database.frontier.c5.v1.physical.common import (
    DATA,
    PROTEIN,
    aligned_rmsd,
    ca_index,
    digest,
    dump,
    read,
    table,
)

SOURCE = HERE.parents[1] / "c5/v1/replication/results/2026-12-29/C5-water-002"
OUT = HERE / "results/2026-12-30/V3"
ARMS = {"ref": 8, "direct": 4, "joint": 4}
SEED = 2026123093
CENTERS = np.array([-60.0, 60.0, 180.0])
TOL = np.array([0.10] * 20 + [0.004, 0.04, 0.10])


def seed(arm, pair, side, use, slot):
    key = [SEED, list(ARMS).index(arm), pair, side, use, slot]
    return int(np.random.SeedSequence(key).generate_state(1, dtype=np.uint64)[0])


def sources():
    check = {
        "baths.npz": "9b334dd336b73e86fb455314462dedd4f80d5cb4d610fcc03ef84a4f5860d822",
        "start.npz": "c63d9a7c5c013afecaaa174561bb8192fd7c8949f1c42cea40c9ec3493426f96",
        "models.json": "654fee1ecfd584234d63cc04dd506e12d25acfda21c73dd4256fbd5c49b6031a",
    }
    for name, value in check.items():
        if digest(SOURCE / name) != value:
            raise ValueError(f"changed {name}")
    if digest(HERE / "PROTOCOL.md") != (HERE / "protocol.sha256").read_text().split()[0]:
        raise ValueError("changed protocol")
    return check


def index():
    rows = (DATA / "warm.gro").read_text().splitlines()[2 : 2 + PROTEIN]
    groups = {}
    for i, row in enumerate(rows):
        groups.setdefault(row[:10].strip(), {})[row[10:15].strip()] = i
    idx, labels = [], []
    for label, d in groups.items():
        atom = next((k for k in ("CG", "CG1", "OG", "OG1", "SG") if k in d), None)
        if atom and all(k in d for k in ("N", "CA", "CB")):
            labels.append(label)
            idx.append([d[k] for k in ("N", "CA", "CB", atom)])
    return np.asarray(idx), labels


def normalize(x):
    n = np.linalg.norm(x, axis=-1, keepdims=True)
    if np.any(n < 1e-9):
        raise ValueError("degenerate bond")
    return x / n


def chi(x):
    """Signed torsion of (..., N/CA/CB/G, xyz) in degrees."""
    n, a, b, g = np.moveaxis(x, -2, 0)
    axis = normalize(b - a)
    u = n - a
    u = u - np.sum(u * axis, axis=-1, keepdims=True) * axis
    return np.rad2deg(
        np.arctan2(np.sum(np.cross(axis, u) * (g - b), axis=-1), np.sum(u * (g - b), axis=-1))
    )


def wrap(x):
    return (x + 180.0) % 360.0 - 180.0


def origin(x, idx):
    d = np.abs(wrap(chi(x[idx])[:, None] - CENTERS))
    return np.where(d.min(1) <= 40.0, d.argmin(1), -1)


def destination(angle, source):
    # -1 is unassigned. Do not join visits to two distinct cores.
    d = np.abs(wrap(angle[..., None] - CENTERS))
    selected = d.argmin(-1)
    return np.where((source >= 0) & (selected != source) & (d.min(-1) <= 30.0), selected, -1)


def confirmations(events, span=3):
    windows = np.lib.stride_tricks.sliding_window_view(events, span, axis=-2)
    inside = (windows[..., 0] >= 0) & (windows == windows[..., :1]).all(-1)
    return np.pad(inside, ((0, 0), (span - 1, 0), (0, 0)))


def progress(prefix, source):
    d = wrap(CENTERS - prefix[:, -1, :, None])
    eligible = (source[:, None] != np.arange(3)) & (source[:, None] >= 0)
    dist = np.where(eligible, np.abs(d), np.inf)
    best = dist.reshape(len(prefix), -1).argmin(1)
    res, target = np.divmod(best, 3)
    turn = d[np.arange(len(prefix)), res, target]
    done = confirmations(destination(prefix, source)).any((1, 2))
    return np.where(done, np.inf, abs(turn)), res, np.sign(turn), done


def allocate(arm, pair, side, priority):
    n = len(priority)
    if arm != "joint":
        return np.arange(n), np.full(n, 1 / n)
    if n != 4:
        raise ValueError("C2 requires four parents per water box")
    order = priority.argsort(kind="stable")
    idx, weights = [], []
    for j, m in enumerate((3, 1)):
        phase = np.random.default_rng(seed(arm, pair, side, 1, j)).random()
        idx.extend(order[2 * j + np.floor((np.arange(m) + phase) * 2 / m).astype(int)])
        weights.extend([0.5 / m] * m)
    return np.array(idx), np.array(weights)


def tangent(x, idx, sign):
    _, a, b, g = x[idx]
    return normalize(np.cross(b - a, g - b)) * sign


def draw(rs, size, atom, axis, active):
    rng = np.random.default_rng(rs)
    coin = rng.random()
    bias = int(active and coin < 0.5)
    noise = rng.normal(size=(size, 3))
    noise[atom] += axis * bias
    z = float(noise[atom] @ axis)
    ratio = float(2 * np.exp(-np.logaddexp(0.0, z - 0.5))) if active else 1.0
    return noise, bias, z, ratio


def retention(ca, ref):
    i, j = np.triu_indices(len(ref), 4)
    use = np.linalg.norm(ref[i] - ref[j], axis=-1) <= 0.8
    return (np.linalg.norm(ca[:, i[use]] - ca[:, j[use]], axis=-1) <= 0.8).mean(-1)


def estimate(x, source, ref, span=3, corrected=True):
    pre, parent = x["pre"], x["parent"]
    full = np.concatenate([pre[parent], x["post"]], axis=1)
    prefix = confirmations(destination(pre, source), span).any(2)
    events = confirmations(destination(full, source), span)
    cdf = np.maximum.accumulate(events.any(2), axis=1)
    w = x["group"] * (x["ratio"] if corrected else 1.0)
    risk = ~prefix.any(1)[parent]
    p_pre = np.maximum.accumulate(prefix, axis=1).mean(0)
    p_post = p_pre[-1] + (risk * w) @ cdf[:, 10:]
    values = np.r_[
        p_pre, p_post, w @ aligned_rmsd(x["ca"], ref), w @ retention(x["ca"], ref), sum(w)
    ]
    return values, events, w
