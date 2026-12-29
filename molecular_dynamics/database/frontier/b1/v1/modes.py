"""Fit one slow coordinate to complete training replicas only. No trajectory joins."""

import numpy as np


def _whiten(c, ridge):
    values, basis = np.linalg.eigh(c)
    return (basis / np.sqrt(np.maximum(values, 0) + ridge)) @ basis.T


def _direction(x, method, lag, ridge):
    if method == "pca":
        return np.eye(x.shape[-1])[0]
    # Slice before flattening so no pair can cross a replica boundary.
    a = x[:, :-lag].reshape(-1, x.shape[-1])
    b = x[:, lag:].reshape(a.shape)
    n = len(a)
    if method == "tica":
        center = (a.mean(0) + b.mean(0)) / 2
        a, b = a - center, b - center
        c = (a.T @ a + b.T @ b) / (2 * n)
        cross = (a.T @ b + b.T @ a) / (2 * n)
        w = _whiten(c, ridge)
        return w @ np.linalg.eigh(w @ cross @ w)[1][:, -1]
    if method == "vamp":
        a, b = a - a.mean(0), b - b.mean(0)
        w0, w1 = _whiten(a.T @ a / n, ridge), _whiten(b.T @ b / n, ridge)
        left = np.linalg.svd(w0 @ (a.T @ b / n) @ w1, full_matrices=False)[0]
        return w0 @ left[:, 0]
    raise ValueError(method)


def fit(train, method, lag, rank, ridge):
    """Return the original-unit affine projection, or None for a degenerate input."""
    if train.ndim != 3 or not 0 < lag < train.shape[1] or not np.isfinite(train).all():
        raise ValueError("invalid feature matrix or lag")
    flat = np.reshape(train, (-1, train.shape[-1])).astype(float)
    center = flat.mean(0)
    scale = flat.std(0)
    scale[scale < 1e-8] = 1
    x = (flat - center) / scale
    eig, pcs = np.linalg.eigh(x.T @ x / len(x))
    keep = np.flatnonzero(eig > 1e-8)[::-1][:rank]
    if not len(keep):
        return None
    pcs = pcs[:, keep]
    reduced = (x @ pcs).reshape(*train.shape[:2], -1)
    weight = (pcs @ _direction(reduced, method, lag, ridge)) / scale
    # Orient by largest standardized loading; no use of true labels.
    if weight[np.argmax(abs(weight * scale))] < 0:
        weight = -weight
    y = (flat - center) @ weight
    # Exact 1D two-means, with >=5% support on each side and no splitting ties.
    z = np.sort(y)
    n = len(z)
    i = np.arange(1, n)
    sums = np.cumsum(z)[:-1]
    left, right = sums / i, (z.sum() - sums) / (n - i)
    gain = i * (n - i) * (right - left) ** 2
    gain[(i < n * 0.05) | (n - i < n * 0.05) | (np.diff(z) < 1e-10)] = -1
    k = np.argmax(gain)
    if gain[k] <= 0:
        return None
    mid, radius = (left[k] + right[k]) / 2, (right[k] - left[k]) / 2
    return {
        "weight": (weight / radius).tolist(),
        "offset": float(-(center @ weight + mid) / radius),
    }


def project(data, model):
    if not np.isfinite(data).all():
        raise ValueError("nonfinite observations")
    if model is None:
        return np.zeros(data.shape[:2])
    return data @ np.array(model["weight"]) + model["offset"]


def autocorrelation(q, lag):
    """Center within each replica; a static between-replica offset gives no evidence."""
    a, b = q[:-lag], q[lag:]
    a, b = a - a.mean(), b - b.mean()
    denominator = np.linalg.norm(a) * np.linalg.norm(b)
    return float(a @ b / denominator) if denominator > 1e-10 else None


def overlap(a, b):
    """Lower of two state Jaccards, matching signs once for the entire panel."""

    def iou(x, y):
        return np.sum(x & y) / max(1, np.sum(x | y))

    return float(max(min(iou(a == i, b == (i ^ flip)) for i in range(2)) for flip in (0, 1)))
