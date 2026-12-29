"""Small local-coordinate models. This module has no path to a reference or a score."""

import numpy as np

N = 32
STEPS = 128
BATCH = 256
SCALE = 0.03  # nm
AA = "ACDEFGHIKLMNPQRSTVWY"


def unit(x):
    norm = np.linalg.norm(x, axis=-1, keepdims=True)
    if np.min(norm) < 1e-10:
        raise ValueError("degenerate local frame")
    return x / norm


def basis(a):
    bond = unit(np.diff(a, axis=0))
    # Endpoint frames use the nearest interior triplet. Axes are rows.
    t = unit(bond[:-1] + bond[1:])
    n = unit(np.cross(bond[:-1], bond[1:]))
    return np.pad(np.stack([t, np.cross(n, t), n], axis=1), ((1, 1), (0, 0), (0, 0)), mode="edge")


def encode(a, seq, esm=None, temperature=320):
    if temperature != 320 or a.shape != (len(seq), 3):
        raise ValueError("requires 320 K and matched starting coordinates")
    i = np.arange(len(a))
    bonds = unit(np.diff(a, axis=0))
    bend = np.pad((bonds[:-1] * bonds[1:]).sum(-1), 1, mode="edge")
    dist = np.linalg.norm(a[:, None] - a, axis=2)
    density = ((dist < 0.95) & (abs(i[:, None] - i) >= 4)).sum(1)
    geometry = np.column_stack(
        [
            np.ones(len(a)),
            bend,
            (density - 6) / 6,
            np.minimum(i, i[::-1]) < 3,
            np.linalg.norm(a - a.mean(0), axis=-1) - 1,
        ]
    )
    if esm is None:
        code = np.eye(20)[[AA.index(x) for x in seq]]
    else:
        # Equal trainable capacity. Projection does not fit on the test sequences.
        proj = np.random.default_rng(173).normal(size=(320, 20))
        code = unit(esm @ proj)
    return np.column_stack([geometry, code])


def local(a, frames):
    x = frames - frames.mean(axis=1, keepdims=True)
    ctr = a - a.mean(0)
    u, _, vt = np.linalg.svd(x.transpose(0, 2, 1) @ ctr)
    u[:, :, -1] *= np.sign(np.linalg.det(u @ vt))[:, None]
    delta = x @ (u @ vt) - ctr
    return np.einsum("fij,ikj->fik", delta, basis(a)) / SCALE


def design(x, t, z):
    # Affine time- and geometry-dependent velocity for linear interpolation paths.
    return np.column_stack([x, (2 * t - 1) * x, z, (2 * t - 1) * z, z * x[:, 2:3], z * x[:, 3:4]])


def fit(samples, seed, flow=False):
    """One draw per site independent of the number of available windows in its root."""
    rng = np.random.default_rng(seed)
    x = np.concatenate([s[0] for s in samples])
    # Tile single batches only for indexing. The two repeated halves have total mass one.
    y = np.concatenate([np.tile(s[1], (8 // len(s[1]), 1, 1)) for s in samples], axis=1)
    bounds = np.cumsum([0] + [len(s[0]) for s in samples])
    shape = (x.shape[1] * 2 + 12, 3) if flow else (x.shape[1], 6)
    w = np.zeros(shape)
    losses = []
    for k in range(1, STEPS + 1):
        domain = rng.integers(len(samples), size=BATCH)
        i = rng.integers(bounds[domain], bounds[domain + 1])
        target = y[rng.integers(8, size=BATCH), i]
        if flow:
            noise = rng.normal(size=target.shape)
            t = rng.random((BATCH, 1))
            inputs = design(x[i], t, (1 - t) * noise + t * target)
            labels = target - noise
        else:
            inputs = x[i]
            labels = np.column_stack([target, target**2])
        error = inputs @ w - labels
        w -= 0.12 * (inputs.T @ error / BATCH + 0.001 * w)
        if k in (1, 8, 16, 32, 64, 96, STEPS):
            losses.append((k, float((error**2).mean())))
    if not np.isfinite(w).all():
        raise ValueError("nonfinite fit")
    return w, losses


def project(a, delta):
    xyz = a + SCALE * np.einsum("fik,ikj->fij", delta, basis(a))
    lengths = np.linalg.norm(np.diff(a, axis=0), axis=1)
    for _ in range(6):
        for offset in (0, 1):
            i = np.arange(offset, len(a) - 1, 2)
            b = xyz[:, i + 1] - xyz[:, i]
            shift = (b - unit(b) * lengths[i, None]) * 0.5
            xyz[:, i] += shift
            xyz[:, i + 1] -= shift
    return xyz


def generate(a, x, w, seed, flow=False):
    z = np.random.default_rng(seed + 10000).normal(size=(N, len(a), 3))
    if flow:
        features = np.tile(x, (N, 1))
        state = z.reshape(-1, 3)
        for k in range(16):
            state += (design(features, k / 16, state) @ w) / 16
    else:
        mean, moment = np.split(x @ w, 2, axis=1)
        z = mean + np.sqrt(np.maximum(moment - mean**2, 0)) * z
    return project(a, z)


def neighbor(a, x, samples, seed):
    descriptors = np.concatenate([s[0] for s in samples])
    labels = np.concatenate([s[1] for s in samples], axis=1)
    nearest = np.argmin(((x[:, None] - descriptors) ** 2).sum(-1), axis=1)
    j = np.random.default_rng(seed + 10000).integers(len(labels), size=(N, len(a)))
    return project(a, labels[j, nearest])
