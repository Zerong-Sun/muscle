def proposals(g, rng):
    """Combine cooperative low-strain motions with independently sampled torsions."""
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
    # Coordinate directions ordered by positional variance per unit contact strain.
    factor = np.linalg.cholesky(stiffness)
    basis = np.linalg.solve(factor, jac[:, 3:-3].reshape(len(jac), -1))
    vals, axes = np.linalg.eigh(basis @ basis.T)
    vals = vals[::-1]
    axes = axes[:, ::-1]
    total = vals.sum()
    share = vals[:2].sum() / total
    gain = np.clip((share - 0.30) / 0.10, 0, 1) * np.clip((vals[0] - 4.0) / 9.0, 0, 1)
    # Give both signs of the collective motion comparable coverage. The signs
    # of the two soft axes are fixed by their effect on the radius of gyration.
    core = (a[3:-3] - a[3:-3].mean(0)).ravel()
    axes *= np.where(axes.T @ (basis @ core) < 0, -1.0, 1.0)[None]
    # Equal mass in all four quadrants. A global tilt is drawn independently
    # per seed. Each point also has its own angle and internal deformation.
    phi = rng.uniform(0.38, 1.18)
    theta = phi + rng.normal(0, 0.082, 64)
    signs = np.array([[1, 1], [-1, -1], [1, -1], [-1, 1]])
    direction = np.stack([np.cos(theta), np.sin(theta)], axis=1) * signs[np.arange(64) % 4]
    main = direction @ (axes[:, :2] / np.sqrt(vals[:2])).T
    # Transfer angular load to multiple deforming contact regions.
    # Bound each response and downweight pairs from the same residue block.
    # Regional loads derive from the four directions, not additional structures.
    anchors = main[:4].copy()
    p0 = np.linalg.solve(factor, stretch)
    strain = (anchors @ p0) * (0.23 * np.sqrt(n - 6))
    distance = norm(a[i] - a[j])
    region = i // 10 * ((n + 9) // 10) + j // 10
    for h, delta in enumerate(strain):
        moving = (distance <= 0.77) & (delta > 0) | (distance >= 0.83) & (delta < 0)
        importance = np.minimum(abs(delta) / 0.085, 1.0) ** 2 * moving
        weight = importance / (0.35 + np.bincount(region, weights=importance)[region])
        response = p0 @ (weight * np.sign(delta))
        response -= axes[:, :2] @ (axes[:, :2].T @ response)
        length = np.linalg.norm(response @ basis)
        if length > 1e-10:
            main[h::4] += 0.255 * response / length
    z = rng.normal(size=(64, len(jac)))
    # Suppress the collective projection of the independently drawn local twist.
    proj = axes[:, : min(10, len(jac) // 2)]
    twist = z - (z @ proj) @ proj.T
    twist /= np.maximum(norm(twist @ basis), 1e-12)[:, None]
    mix = rng.uniform(0.34, 0.45, (64, 1))
    diffuse = z / np.maximum(norm(z @ basis), 1e-9)[:, None]
    proposal = gain * (main + mix * twist) + (1 - gain) * diffuse
    w = np.linalg.solve(factor.T, proposal.T).T
    # On more compliant chains a larger rotation is needed to mobilize contacts.
    amplitude = rng.uniform(0.210, 0.252, size=(64, 1, 1)) * (1 + 0.17 * gain)
    move = (w @ flat).reshape(64, n, 3)

    def scale(d):
        radius = np.sqrt((norm(d[:, 3:-3]) ** 2).mean(axis=1))
        return d * amplitude / np.maximum(radius[:, None, None], 1e-12)

    move = scale(move)
    move = scale(move / np.sqrt(1 + (norm(move)[..., None] / 0.61) ** 2))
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
