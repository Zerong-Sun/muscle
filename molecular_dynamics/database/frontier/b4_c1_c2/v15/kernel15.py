"""An auditable Metropolis-Hastings kernel on a finite torsion orbit."""

import numpy as np

RT = 0.00831446261815324 * 320.0
N = 120
PILOT = np.arange(0, N, 10)
SEED = 20261231


def normalize(logw):
    x = np.asarray(logw, dtype=float)
    if not np.isfinite(x).all():
        raise ValueError("nonfinite log weights")
    y = np.exp(x - x.max())
    return y / y.sum()


def proposal(pilot):
    if np.shape(pilot) != PILOT.shape:
        raise ValueError("expected 12 coarse energies")
    i = np.arange(N)
    coarse = normalize(-np.asarray(pilot) / RT)[((i + 5) // 10) % 12] / 10
    bias = normalize(25 * np.cos(2 * np.pi * (i - 4) / N))
    return 0.1 / N + 0.5 * coarse + 0.4 * bias[(i[None, :] - i[:, None]) % N]


def operator(logp, q, reverse=True):
    logp, q = np.asarray(logp), np.asarray(q)
    if (
        q.shape != (len(logp), len(logp))
        or not np.isfinite(logp).all()
        or not np.all(q > 0)
        or not np.allclose(q.sum(axis=1), 1.0, atol=1e-12, rtol=0)
    ):
        raise ValueError("positive row-stochastic proposal and finite log target required")
    ratio = logp[None, :] - logp[:, None]
    if reverse:
        ratio += np.log(q.T) - np.log(q)
    p = q * np.exp(np.minimum(0.0, ratio))
    p[np.diag_indices(len(logp))] += 1.0 - p.sum(axis=1)
    return p


def audit(pi, p):
    flow = pi[:, None] * p
    return float(abs(flow - flow.T).max()), float(abs(pi @ p - pi).sum() / 2)


def draw(energy, seed, steps=64):
    cache = {}

    def e(i):
        if i not in cache:
            cache[i] = float(energy(i))
            if not np.isfinite(cache[i]):
                raise ValueError("nonfinite energy")
        return cache[i]

    q = proposal([e(int(i)) for i in PILOT])
    rng = np.random.default_rng(seed)
    i = 0
    trace = []
    for _ in range(steps):
        j = int(rng.choice(N, p=q[i]))
        loga = min(0.0, (e(i) - e(j)) / RT + np.log(q[j, i]) - np.log(q[i, j]))
        u = float(rng.random())
        ok = u < np.exp(loga)
        trace.append((i, j, e(i), e(j), q[i, j], q[j, i], loga, u, int(ok)))
        if ok:
            i = j
    return i, np.array(trace), len(cache)


def empirical(p, seed):
    cdf = p.cumsum(axis=1)
    cdf[:, -1] = 1.0
    rng = np.random.default_rng(seed)
    state = np.zeros(8, dtype=int)
    samples = []
    for u in rng.random((2304, 8)):
        state = (u[:, None] >= cdf[state]).sum(axis=1)
        samples.append(state)
    return np.bincount(np.ravel(samples[256:]), minlength=N) / (2048 * 8)


def evaluate(energy, k):
    logp = -(energy[::2] - energy.min()) / RT
    pi = normalize(logp)
    q = proposal(energy[::2][PILOT])
    z = np.exp(1j * np.pi * np.arange(2 * N) / N)
    out = dict(
        underflow=int(sum(pi == 0)),
        grid_delta=abs(pi @ z[::2] - normalize(-(energy - energy.min()) / RT) @ z),
    )
    for tag, p in [("raw", q), ("energy", operator(logp, q, False)), ("mh", operator(logp, q))]:
        out[tag + "_balance"], out[tag + "_tv"] = audit(pi, p)
        out[tag + "_sample_tv"] = float(abs(empirical(p, SEED + k) - pi).sum() / 2)
    return out
