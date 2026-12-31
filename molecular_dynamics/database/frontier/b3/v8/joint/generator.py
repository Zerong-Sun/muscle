def proposals(g, rng):
    """Smooth vector fields from the chain and its non-local contact graph."""
    import numpy as np
    from model import align, norm

    a = g.a
    n = len(a)
    i = np.arange(n)
    gap = abs(i[:, None] - i)
    dist = norm(a[:, None] - a)
    weights = 1.0 * (gap == 1) + 0.4 * (gap == 2)
    weights += 0.25 * ((gap >= 3) & (dist < 0.92))
    vals, eigen = np.linalg.eigh(np.diag(weights.sum(1)) - weights)
    # Four independent central fields with antipodal partners.
    modes = eigen[:, 1:9] / np.maximum(vals[1:9], vals[2]) ** 0.75
    groups = np.arange(32) % 4
    axis = rng.normal(size=(4, 2, 3))
    axis /= np.maximum(norm(axis)[..., None], 1e-12)
    z = rng.normal(size=(32, modes.shape[1], 3)) * 0.075
    z[:, :2] += axis[groups]
    move = np.einsum("nm,bmk->bnk", modes, z)
    move = np.concatenate([move, -move])
    amplitude = rng.uniform(0.187, 0.224, (64, 1, 1))

    # Scale extra directions by the interior RMS of the original field.
    def unit(v):
        return v / np.maximum(np.sqrt(np.mean(norm(v[:, 3:-3])**2, axis=1))[:, None, None], 1e-10)
    high = eigen[:, 9:17] @ rng.normal(size=(32, 8, 3))
    low = move[:32]
    # Isolate a flexible stretch. Penalize non-local packing, preserve the
    # anchoring ends with a raised cosine, and rotate around the end chord.
    width = rng.integers(4, 10, 32)
    density = ((gap >= 4) & (dist < .90)).sum(1)
    smooth = np.convolve(density, np.ones(5)/5, mode="same")
    weight = (1 + smooth)**-1.5
    weight[:6] = weight[-6:] = 0.
    center = rng.choice(n, size=32, p=weight/weight.sum())
    left, right = np.maximum(1,center-width), np.minimum(n-2,center+width)
    t = (i[None,:]-left[:,None])/(right-left)[:,None]
    envelope = np.sin(np.pi*np.clip(t,0,1))**2
    chord = a[right]-a[left]
    chord /= np.maximum(norm(chord)[:,None],1e-12)
    loop = np.cross(chord[:,None,:], a[None,:,:]-a[left,None,:]) * envelope[...,None]
    loop *= rng.choice([-1,1],size=(32,1,1))
    # Pair every motion with its opposite. No extra candidates or resampling.
    field = unit(low) + 0.22 * unit(high) + 0.22 * unit(loop)
    move = np.concatenate([field,-field])
    move = align(a + 0.001 * move, a) - a
    def scale(d):
        radius = np.sqrt((norm(d[:, 3:-3]) ** 2).mean(axis=1))
        return d * amplitude / np.maximum(radius[:, None, None], 1e-12)

    move = scale(move)
    move = scale(move / np.sqrt(1 + (norm(move)[..., None] / 0.58) ** 2))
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
