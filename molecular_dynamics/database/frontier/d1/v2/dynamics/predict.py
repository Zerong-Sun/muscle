"""Inference on observed distance bands only. No trajectory files or scoring imports."""

import hashlib
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
DEFAULT = HERE / "runs/2026-12-29-D1-T02"
SEEDS = (17, 29, 43)
ARMS = ("G4", "G5-time", "G4-no-history")
SHAPE = (3, 4, 3, 2, 2, 6)
PROFILES = int(np.prod(SHAPE))


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def key(fold, stride, arm, seed):
    return f"{fold}__{stride}__{arm}__{seed}"


def labels(distance, baseline, local):
    """Causal profile and integer band at every saved frame and pair. No future inputs."""
    band = np.floor(distance * 10 + 0.5).astype(int)
    moved = np.diff(band, axis=0, prepend=band[:1])
    time = np.arange(len(distance))[:, None]
    start = np.maximum.accumulate(np.where(moved, time, 0), axis=0)
    pair = np.arange(distance.shape[1])
    side = np.sign(moved[start, pair]) + 1
    phase = np.floor((distance * 10 + 0.5 - band) * 4).astype(int)
    rel = np.sign(band - np.floor(baseline * 10 + 0.5).astype(int)) + 1
    features = (side, phase[start, pair], rel, baseline < 0.8, local, np.minimum(time - start, 5))
    return np.ravel_multi_index(features, SHAPE), band, start


def distribution(table, profile, age, n):
    """Return cumulative event probabilities and survival conditional on no earlier exit."""
    ids = profile[..., None] // 6 * 6 + np.minimum(age[..., None] + np.arange(n), 5)
    hazard = table[ids]
    survival = np.cumprod(hazard[..., 0], axis=-1)
    before = np.concatenate([np.ones_like(survival[..., :1]), survival[..., :-1]], axis=-1)
    incidence = np.cumsum(before[..., None] * hazard[..., 1:], axis=-2)
    return np.concatenate([survival[..., None], incidence], axis=-1), before.sum(-1)


def predict_exit(
    domain, initial_nm, history_nm, i, j, *, stride=1, arm="G4", seed=17, horizon=8, run=None
):
    """Predict first observed exit after the last frame. Provide a contiguous 320 K prefix.

    i and j use zero-based C-alpha indexing. history_nm must be from one unbiased
    FF14SB/OBC2 segment, sampled at 0.2*stride ps. This API cannot validate provenance.
    The G5-time control represents artificial order and cannot be interpreted as kinetics.
    """
    path = DEFAULT if run is None else Path(run)
    frozen = json.loads((path / "freeze.json").read_text())
    if sha(path / "tables.npz") != frozen["files"]["tables.npz"]:
        raise ValueError("changed conditional predictions")
    if stride not in (1, 2) or seed not in SEEDS or arm not in ARMS:
        raise ValueError("unsupported sampling grid, seed or arm")
    if not isinstance(horizon, int) or not 1 <= horizon <= 8:
        raise ValueError("horizon is one to eight saved intervals")
    item = frozen["domains"][domain]
    a, x = np.asarray(initial_nm, dtype=float), np.asarray(history_nm, dtype=float)
    if a.shape != (item["length"], 3) or sha_array(a) != item["initial_hash"]:
        raise ValueError("unrecognized prepared starting structure")
    if x.ndim != 3 or not len(x) or x.shape[1:] != a.shape or not np.isfinite(x).all():
        raise ValueError("provide a finite prefix of one trajectory")
    lengths = np.linalg.norm(np.diff(x, axis=1), axis=-1)
    if lengths.max() > 0.45 or lengths.min() < 0.25:
        raise ValueError("check C-alpha order and nm units")
    if not (0 <= i < j < len(a) and j - i >= 4):
        raise ValueError("invalid pair")
    base = np.linalg.norm(a[i] - a[j])
    if base >= 0.95:
        raise ValueError("pair outside reference panel")
    distance = np.linalg.norm(x[:, i] - x[:, j], axis=-1)
    profiles, bands, starts = labels(distance[:, None], np.array([base]), np.array([j - i <= 7]))
    age = len(x) - 1 - starts[-1, 0]
    with np.load(path / "tables.npz") as archive:
        table = archive[key(item["fold"], stride, arm, seed)]
    probs, mean = distribution(table, profiles[-1, 0], age, horizon)
    dt = 0.2 * stride
    return dict(
        domain=domain,
        fold=item["fold"],
        arm=arm,
        seed=seed,
        pair=[i, j],
        observed_band=int(bands[-1, 0]),
        entry_known=bool(starts[-1, 0]),
        age_steps=int(age),
        times_ps=(dt * np.arange(1, horizon + 1)).tolist(),
        survival=probs[:, 0].tolist(),
        exit_down=probs[:, 1].tolist(),
        exit_up=probs[:, 2].tolist(),
        restricted_mean_ps=float(mean * dt),
        task="observed_distance_band_only",
        negative_control=arm == "G5-time",
        valid_state_clock=False,
        valid_population=False,
    )


def sha_array(x):
    return hashlib.sha256(np.ascontiguousarray(x, dtype="<f8").tobytes()).hexdigest()
