"""Dimensionless synthetic process with three wells and two incoming directions."""

import numpy as np

TRAIN = (-1.0, 0.0, 1.0)
TEST = (-0.5, 1.5)
TICKS = 12
SIGMA = np.array([0.13, 0.15, 0.17])
F = np.array([0.05, 0.55, 0.93])
G = np.array([0.81, 0.07, 0.39])


def truth(c):
    """Each step holds or moves by one on a ring. Edge visitation at jumps is uniform."""
    mean = np.array([-2 + 0.16 * c, 0.23 * c, 2 - 0.15 * c])
    sign = np.array([-1, 1])
    logit = np.array([-3 + 0.65 * c, -1.4 - 0.6 * c, 0.42 + 0.25 * c])[:, None] + sign * np.array(
        [[0.4], [-0.45], [0.32]]
    )
    h = 1 / (1 + np.exp(-logit))
    cw = np.broadcast_to(1 / (1 + np.exp(-sign * (1.3 - 0.32 * c))), h.shape)
    weight = (1 / h).sum(1)
    return mean, weight / weight.sum(), h, cw


def draw(seed, c, n):
    """Independent evidence streams. Only training environments can be queried."""
    if c not in TRAIN:
        raise ValueError("Held condition")
    mu, p, h, cw = truth(c)

    def stream(i):
        return np.random.default_rng([seed, TRAIN.index(c), i])

    local = mu[:2] + SIGMA[:2] * stream(1).normal(size=(n, 2))
    # Exactly integrate x''=-(x-mu)/sigma^2 for a quarter period with unit-mass v~N(0,1).
    raw = mu[2] + 0.8 + SIGMA[2] * stream(2).normal(size=n)
    corrected = mu[2] + SIGMA[2] * stream(3).normal(size=n)
    occupancy = stream(4).choice(3, n, p=p)
    forward = stream(5).binomial(1, p @ F, size=n)
    launch = stream(6)
    entry = launch.integers(2, size=n)
    d = entry.copy()
    paths = np.zeros((n, TICKS + 1), int)
    paths[:, 0] = launch.integers(3, size=n)
    for t in range(TICKS):
        i = paths[:, t]
        move = launch.random(n) < h[i, d]
        d = np.where(move, (launch.random(n) < cw[i, d]).astype(int), d)
        paths[:, t + 1] = (i + move * (2 * d - 1)) % 3
    shuffled = paths.copy()
    shuffled[:, 1:] = stream(7).permuted(paths[:, 1:], axis=1)
    np.testing.assert_array_equal(np.sort(paths, axis=1), np.sort(shuffled, axis=1))
    return dict(
        local=local,
        raw=raw,
        corrected=corrected,
        occupancy=occupancy,
        forward=forward,
        entry=entry,
        paths=paths,
        shuffled=shuffled,
    )


def counts(paths, entry):
    """Sufficient statistics for censored geometric waits and marked exits."""
    if paths.shape != (len(entry), TICKS + 1):
        raise ValueError("Incomplete exposure")
    totals = np.zeros((3, 6), int)
    d = entry
    for t in range(TICKS):
        i, j = paths[:, t], paths[:, t + 1]
        changed = i != j
        clockwise = (j - i) % 3 == 1
        edge = 2 * i + d
        for row, keys in zip(totals, (edge, edge[changed], edge[clockwise]), strict=True):
            row += np.bincount(keys, minlength=6)
        d = np.where(changed, clockwise, d)
    return totals.reshape(3, 3, 2)


def transition(h, q):
    matrix = np.zeros((6, 6))
    for i, d in np.ndindex(3, 2):
        e = 2 * i + d
        matrix[e, e] = 1 - h[i, d]
        matrix[e, 2 * ((i + 1) % 3) + 1] = h[i, d] * q[i, d]
        matrix[e, 2 * ((i - 1) % 3)] = h[i, d] * (1 - q[i, d])
    return matrix
