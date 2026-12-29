"""Independent alternating renewal paths. Send only observed scalar paths to the predictor."""

import math

import numpy as np


def median(mixture, minimum=1):
    def survival(t):
        return sum(w * (1 - p) ** t for w, p in mixture)

    level = survival(minimum - 1) / 2
    t = minimum
    while survival(t) > level:
        t += 1
    return t


def oracle(spec):
    _, _, rho, *mixtures = spec
    lag = math.ceil(-1 / math.log(rho))
    return [{"full": median(m), "confirmed": median(m, 3), "relax": lag} for m in mixtures]


def path(rng, n, rho, distributions):
    # Start with an unobserved entry history; the first spell is excluded from life estimates.
    side = int(rng.integers(0, 2))
    state = np.full(n, -1, dtype=np.int8)
    k = 0
    while k < n:
        mixture = distributions[side]
        p = mixture[0][1]
        if len(mixture) == 2 and rng.random() >= mixture[0][0]:
            p = mixture[1][1]
        length = rng.geometric(p)
        state[k : k + length] = side
        k += length
        side = 1 - side
    # Store an independent bounded stationary refresh process with autocorrelation rho**lag.
    noise = rng.uniform(-0.18, 0.18, n)
    changed = rng.random(n) > rho
    last = np.maximum.accumulate(np.where(changed, np.arange(n), 0))
    return 2 * state - 1 + noise[last]


def observations(seed, spec):
    replicas, frames, rho, *distributions = spec
    rng = np.random.default_rng(seed)
    return np.stack([path(rng, frames, rho, distributions) for _ in range(replicas)])
