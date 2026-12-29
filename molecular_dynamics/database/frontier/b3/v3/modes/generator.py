"""Elastic proposals with collective mode mixtures and local distance projection."""

import numpy as np
from model import align, norm, rms


def basis(g):
    # Work on the internal mass distribution. Remove translation and rotation.
    a = g.a
    x = a[3:-3]
    x = x - x.mean(0)
    modes = g.modes - g.modes[:, 3:-3].mean(1, keepdims=True)
    inertia = np.eye(3) * (x * x).sum() - x.T @ x
    omega = np.linalg.solve(inertia, np.cross(x, modes[:, 3:-3]).sum(1).T).T
    modes = modes - np.cross(omega[:, None], a - a[3:-3].mean(0))
    # Suppress single-site spikes, including floppy tails.
    amp = norm(modes[:, 3:-3])
    scale = np.maximum(np.sqrt(np.mean(amp**2, axis=1)), 1e-9)
    modes /= scale[:, None, None]
    modes /= np.maximum(1, norm(modes) / 3.8)[:, :, None]
    # Participation ratio downweights a direction confined to a few atoms.
    q = norm(modes[:, 3:-3]) ** 2
    part = q.mean(1) ** 2 / np.maximum((q * q).mean(1), 1e-9)
    return modes, part


def project(a, pool):
    # Relax purely geometric distance errors. No energies, target readout, or MD.
    edges = np.array(np.triu_indices(len(a), 1))
    ref = norm(a[edges[0]] - a[edges[1]])
    i, j = edges[:, (ref < 0.86) & ((edges[1] - edges[0]) > 3)]
    target = norm(a[i] - a[j])
    gaps = [norm(a[d:] - a[:-d]) for d in (1, 2, 3)]
    for sweep in range(24):
        if sweep % 3 == 0 and len(i):
            v = pool[:, j] - pool[:, i]
            length = np.maximum(norm(v), 1e-9)
            # Lower bound only. Weak nonlocal contacts may open freely.
            cap = np.minimum(0.46, target * 0.98)
            push = v * (0.33 * np.maximum(0, cap / length - 1))[..., None]
            for k, row in enumerate(push):
                np.add.at(pool[k], i, -row)
                np.add.at(pool[k], j, row)
        for d, w in ((3, 0.08), (2, 0.14), (1, 0.42)):
            v = pool[:, d:] - pool[:, :-d]
            corr = w * v * (1 - gaps[d - 1] / np.maximum(norm(v), 1e-9))[:, :, None]
            pool[:, :-d] += corr
            pool[:, d:] -= corr
    return align(pool, a)


def proposals(g, rng):
    modes, part = basis(g)
    prior = (0.12 + part) / np.sqrt(np.arange(1, 7))
    # Two prominent soft directions, both signs. Other rays mix multiple modes.
    chosen = rng.choice(6, size=2, replace=False, p=prior / prior.sum())
    coeff = rng.normal(size=(32, 6)) * np.sqrt(prior)[None]
    coeff /= np.maximum(norm(coeff), 1e-9)[:, None]
    coeff[:6] = np.eye(6)
    coeff[6:26] = np.eye(6)[np.repeat(chosen, 10)] + 0.19 * coeff[6:26]
    dx = (coeff @ modes.reshape(6, -1)).reshape(32, -1, 3)
    size = rng.uniform(0.145, 0.255, 32)
    size[:6] = rng.uniform(0.158, 0.194, 6)
    dx *= (size / np.maximum(rms(g.a + dx, g.a), 1e-9))[:, None, None]
    return project(g.a, g.a + np.concatenate((dx, -dx)))
