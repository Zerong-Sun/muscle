"""Short-time first-passage benchmark with one common velocity refresh."""

import json
from pathlib import Path

import numpy as np

from molecular_dynamics.database.frontier.c5.v1.physical.common import (
    aligned_rmsd,
    ca_index,
    digest,
)

HERE = Path(__file__).resolve().parent
RAW = HERE.parents[1] / "c5/v1/replication/results/2026-12-29/C5-water-002"
ROOT = 2026123021
ARMS = {"ref": 8, "direct": 4, "joint": 4, "small": 2}
BOUNDARY = 0.03627127719096826
LIMITS = np.array([0.10] * 10 + [0.002, 0.02, 0.10])
OUT = HERE / "results/2026-12-30/V1"


def check_sources():
    checks = {
        "baths.npz": "9b334dd336b73e86fb455314462dedd4f80d5cb4d610fcc03ef84a4f5860d822",
        "start.npz": "c63d9a7c5c013afecaaa174561bb8192fd7c8949f1c42cea40c9ec3493426f96",
        "models.json": "654fee1ecfd584234d63cc04dd506e12d25acfda21c73dd4256fbd5c49b6031a",
    }
    for name, expected in checks.items():
        if digest(RAW / name) != expected:
            raise ValueError(f"input changed {name}")
    if digest(HERE / "PROTOCOL.md") != (HERE / "protocol.sha256").read_text().split()[0]:
        raise ValueError("protocol changed")
    return checks


def anchors():
    with np.load(RAW / "start.npz") as f:
        return f["explicit"], f["mass"]


def seed(arm, pair, stage, slot):
    return int(
        np.random.SeedSequence([ROOT, list(ARMS).index(arm), pair, stage, slot]).generate_state(
            1, dtype=np.uint64
        )[0]
    )


def direction(x, ref, sigma):
    """Row-vector gradient of aligned RMSD in the standardized CA noise coordinates."""
    a = x - x.mean(0)
    b = ref - ref.mean(0)
    u, _, vt = np.linalg.svd(a.T @ b)
    u[:, -1] *= np.linalg.det(u @ vt)
    rot = u @ vt
    # Envelope theorem: the optimizing rotation need not be differentiated.
    grad = (a - b @ rot.T) * sigma[:, None]
    norm = np.linalg.norm(grad)
    if not np.isfinite(norm) or norm < 1e-12:
        raise ValueError("undefined shooting direction")
    return grad / norm


def allocate(progress, arm, pair):
    n = len(progress)
    if arm in ("direct", "ref"):
        return np.arange(n), np.full(n, 1 / n)
    if n % 4:
        raise ValueError("need four equal subquotas")
    order = np.argsort(-np.array(progress), kind="stable")
    parents, weights = [], []
    for j, k in enumerate([3 * n // 4, n // 4]):
        group = order[j * n // 2 : (j + 1) * n // 2]
        phase = np.random.default_rng(seed(arm, pair, 1, j)).random()
        parents.extend(group[((np.arange(k) + phase) * len(group) / k).astype(int)])
        weights.extend([0.5 / k] * k)
    return np.array(parents), np.array(weights)


def refresh(arm, rs, unit, ca, sigma):
    rng = np.random.default_rng(rs)
    biased = arm in ("joint", "small")
    shift = int(biased and rng.random() < 0.5)
    z = rng.normal(size=(len(sigma), 3))
    z[ca] += shift * unit
    projection = float(np.sum(z[ca] * unit))
    ratio = float(2 * np.exp(-np.logaddexp(0, projection - 0.5))) if biased else 1.0
    return z * sigma[:, None], shift, projection, ratio


def observables(frames, ref):
    rmsd = aligned_rmsd(frames, ref)
    cdf = np.maximum.accumulate(rmsd >= BOUNDARY, axis=-1)
    a, b = np.triu_indices(len(ref), 4)
    native = np.linalg.norm(ref[a] - ref[b], axis=-1) <= 0.8
    a, b = a[native], b[native]
    end = frames[:, -1].astype(float)
    retention = (np.linalg.norm(end[:, a] - end[:, b], axis=-1) <= 0.8).mean(-1)
    values = np.column_stack([cdf, rmsd[:, -1], retention, np.ones(len(frames))])
    if not np.isfinite(values).all():
        raise ValueError("invalid observation")
    return values, int(len(a))


def validate_archive(path):
    initial, _ = anchors()
    ref = initial[ca_index()]
    with np.load(path, allow_pickle=False) as data:
        x = {k: data[k] for k in data.files}
    pair = int(x["pair"])
    arm = str(x["arm"])
    n = 2 * ARMS[arm]
    assert x["prefix"].shape == x["suffix"].shape == (n, 5, 35, 3)
    assert np.isfinite(x["energy"]).all()
    parents, parents_weight = allocate(aligned_rmsd(x["prefix"][:, -1], ref), arm, pair)
    np.testing.assert_array_equal(x["parent"], parents)
    np.testing.assert_allclose(x["group_weight"], parents_weight, atol=1e-13, rtol=0)
    ratio = (
        2 * np.exp(-np.logaddexp(0, x["project"] - 0.5))
        if arm in ("joint", "small")
        else np.ones(n)
    )
    np.testing.assert_allclose(ratio, x["ratio"], atol=1e-12, rtol=0)
    frames = np.concatenate((x["prefix"][parents], x["suffix"]), axis=1)
    values, native = observables(frames, ref)
    np.testing.assert_allclose(values, x["scores"], atol=1e-12, rtol=0)
    return x, native


def save_json(path, obj):
    with path.open("x") as stream:
        json.dump(obj, stream, indent=2, allow_nan=False)
        stream.write("\n")
