def proposals(g, rng):
    """Concentrate radial draws only when one collective direction carries >=1/4 variance."""
    import numpy as np
    from model import align, norm

    a = g.a
    n = len(a)
    site = np.arange(n)
    i, j = g.core[:, g.d0 < 0.90]
    # A boundary costs one unit per nonlocal contact straddling the cut.
    load = np.cumsum(np.bincount(i, minlength=n) - np.bincount(j, minlength=n))
    cuts = np.arange(3, n - 4)
    parts = np.array_split(cuts, min(28, max(4, len(cuts) // 5)))
    hinges = np.array([p[load[p].argmin()] for p in parts])
    hinges = np.unique(np.r_[hinges, hinges + 1])
    # Linearized rotations of the entire chain beyond each of the selected
    # virtual bonds. Interior rigid translations and rotations cost no strain.
    axis = a[hinges + 1] - a[hinges]
    axis /= norm(axis)[:, None]
    jac = np.cross(axis[:, None], a[None] - a[hinges, None])
    jac *= (site[None, :] > hinges[:, None])[..., None]
    jac -= jac[:, 3:-3].mean(axis=1, keepdims=True)
    rotations = np.cross(np.eye(3)[:, None, :], a - a[3:-3].mean(0))
    rigid = rotations[:, 3:-3].reshape(3, -1)
    beta = jac[:, 3:-3].reshape(len(jac), -1) @ rigid.T @ np.linalg.pinv(rigid @ rigid.T)
    jac -= np.einsum("ij,jkl->ikl", beta, rotations)
    # Penalize changes in contact distances, not shear tangent to the interface.
    u = a[i] - a[j]
    u /= norm(u)[:, None]
    stretch = np.einsum("kij,ij->ki", jac[:, i] - jac[:, j], u)
    stiffness = stretch @ stretch.T + np.diag(0.07 + 0.002 * load[hinges])
    # A single unconstrained linker can otherwise absorb nearly the entire
    # motion. Cap leverage most strongly when few contacts bridge the linker.
    weak = load[n // 5 : n - n // 5].min()
    flat = jac.reshape(len(jac), -1)
    stiffness += (0.20 + 15 / (1 + (weak / 8) ** 2)) * (flat @ flat.T) / n
    # Project outward/inward loads applied to ten independently weighted regions
    # into the low-strain subspace. Normalize in the whitened torsion metric.
    factor = np.linalg.cholesky(stiffness)
    core = a[3:-3] - a[3:-3].mean(0)
    basis = np.linalg.solve(factor, jac[:, 3:-3].reshape(len(jac), -1))
    load_map = (basis.reshape(len(jac), -1, 3) * core).sum(-1)
    loads = np.stack([load_map[:, p].sum(1) for p in np.array_split(np.arange(len(core)), 10)])
    principal = loads.sum(0)
    response = principal @ basis
    fraction = (response @ response) / max(1e-15, (principal @ principal) * (basis * basis).sum())
    # Increase displacement on flexible chains. Hold back for stiff and diffuse networks.
    vals = np.linalg.eigvalsh(basis @ basis.T)
    share = vals[-2:].sum() / vals.sum()
    support = np.clip((share - 0.28) / 0.13, 0.0, 1.0)
    if fraction < 0.25:
        w = np.linalg.solve(factor.T, rng.normal(size=(len(jac), 64))).T
        amplitude = rng.uniform(0.195, 0.247, size=(64, 1, 1)) * (1 + 0.21 * support)
    else:
        # Use broader angular support to avoid near-duplicate low-strain conformers.
        perturb = rng.normal(size=(64, len(jac)))
        fields = rng.normal(size=(64, 10)) * rng.uniform(0.05, 0.7, (64, 1))
        tilted = (1 + fields) @ loads
        tilted /= np.maximum(norm(tilted), 1e-12)[:, None]
        noise = rng.uniform(0.50, 1.10, (64, 1))
        signal = tilted * rng.choice([-1.0, 1.0], (64, 1))
        w = np.linalg.solve(factor.T, (signal + noise * perturb / np.sqrt(len(jac))).T).T
        amplitude = rng.uniform(0.177, 0.240, size=(64, 1, 1))
    move = (w @ flat).reshape(64, n, 3)

    def scale(d):
        radius = np.sqrt((norm(d[:, 3:-3]) ** 2).mean(axis=1))
        return d * amplitude / np.maximum(radius[:, None, None], 1e-12)

    move = scale(move)
    move = scale(move / np.sqrt(1 + (norm(move)[..., None] / 0.52) ** 2))
    x = a + move
    # Restore local distances and relieve compressed contacts by simultaneous
    # geometric projections. No dynamics or extra proposal draws.
    q, r = np.triu_indices(n, 3)
    close = norm(a[q] - a[r]) < 1.65
    q, r = q[close], r[close]
    a1 = norm(a[1:] - a[:-1])
    a2 = norm(a[2:] - a[:-2])
    a3 = norm(a[3:] - a[:-3])
    for k in range(32):
        if k in (0, 12):
            v = x[:, q] - x[:, r]
            h, p = np.where(np.einsum("...i,...i->...", v, v) < 0.50**2)
            b, c = q[p], r[p]
        step = np.zeros_like(x)
        for span, ref, weight in ((1, a1, 0.32), (2, a2, 0.14), (3, a3, 0.09 if k < 24 else 0.00)):
            if not weight:
                continue
            d = x[:, span:] - x[:, :-span]
            correction = weight * d * (1 - ref / np.maximum(norm(d), 1e-12))[..., None]
            step[:, span:] -= correction
            step[:, :-span] += correction
        d = x[h, b] - x[h, c]
        dr = 0.3 * d * np.maximum(0, 0.36 / np.maximum(norm(d), 1e-12) - 1)[:, None]
        np.add.at(step, (h, b), dr)
        np.add.at(step, (h, c), -dr)
        x += step
    return align(x, a)
