"""Linear response to a radial perturbation and local distance projection."""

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
    """Redistribute size along compliant directions under random, internal radial loads."""
    modes, part = basis(g)
    x = g.a[3:-3] - g.a[3:-3].mean(0)
    i, j = g.core[:, g.d0 < 0.90]
    v = g.a[i] - g.a[j]
    v /= norm(v)[:, None]
    strain = np.einsum("kij,ij->ki", modes[:, i] - modes[:, j], v)
    stiffness = strain @ strain.T
    scale = max(1e-8, np.trace(stiffness))
    compliance = np.linalg.inv(stiffness + np.eye(6) * 0.01 * scale)
    # Applying loads to different subsets allows simultaneous shape and size changes.
    n = len(x)
    chunks = np.array_split(np.arange(n), min(n, 10))
    loads = np.stack([(modes[:, 3:-3][:, ids] * x[ids]).sum((1, 2)) for ids in chunks])
    random_weights = rng.normal(size=(64, len(chunks)))
    direction = rng.choice([-1.0, 1.0], 64)
    magnitude = rng.uniform(0.16, 0.25, 64)
    spread = rng.uniform(0.08, 0.65, 64)
    drive = (1 + random_weights * spread[:, None]) @ loads
    coef = drive @ compliance
    # An independent, isotropic perturbation in the same soft subspace.
    coef /= np.maximum(norm(coef)[:, None], 1e-12)
    coef += rng.normal(size=coef.shape) * (0.035 * np.sqrt(part))[None, :]
    dx = (coef @ modes.reshape(6, -1)).reshape(64, -1, 3)
    delta = direction * magnitude / np.maximum(rms(g.a + dx, g.a), 1e-9)
    return project(g.a, g.a + dx * delta[:, None, None])
