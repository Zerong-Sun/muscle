"""Full-atom development proposals from one structure. Lengths in nm, angles in rad."""

import common  # noqa: F401

# isort: split
import closure
import crossing
import elastic
import numpy as np
from torsions import align, norm


def close(chain, angles, ca):
    """Newton correction on four distances per disulfide. No local displacement cap."""
    for shrink in range(5):
        z = angles * 0.70**shrink
        for _ in range(12):
            y = chain.coords(z)
            delta = norm(y[chain.i] - y[chain.j]) - chain.target
            err = abs(delta).max(initial=0.0)
            if err < 2e-9:
                if (chain.hand(y) * chain.orientation >= 0).all():
                    return align(y, chain.x, ca), float(err), shrink
                break
            j = chain.jac(y)
            dz = j.T @ np.linalg.solve(j @ j.T + chain.reg, delta)
            if abs(dz).max() > 0.35:
                break
            z -= dz
    return chain.x.copy(), 0.0, 5


def indices(top):
    backbone, chiral, side = [], [], []
    for res in top.residues():
        atom = {a.name: a.index for a in res.atoms()}
        if "CA" not in atom:
            continue
        backbone.extend(atom[k] for k in ("N", "CA", "C"))
        if "CB" in atom:
            chiral.append([atom[k] for k in ("CA", "N", "C", "CB")])
        if "CB" in atom and res.name not in ("PRO", "CYS", "CYX", "ALA"):
            movable = [
                v
                for k, v in atom.items()
                if k not in ("N", "CA", "C", "O", "CB", "HA", "HN", "H", "HT1", "HT2", "HT3")
            ]
            side.append((atom["CA"], atom["CB"], np.array(movable, int)))
    return np.array(backbone), np.array(chiral).T, side


def orientation(x, atoms):
    c, n, b, s = x[atoms]
    return np.einsum("ij,ij->i", np.cross(n - c, b - c), s - c)


def swept(x, y):
    """Minimum non-neighbor vertex distance over the straight backbone interpolation.

    A crossing of nonadjacent edges implies some end vertices are at most the
    longest edge apart, except for consecutive vertices on separate edges.
    Use a conservative bound for edges separated by at least two other edges.
    This is only a rejection screen, not a physical path.
    """
    i, j = np.triu_indices(len(x), 2)
    r = x[i] - x[j]
    d = (y[i] - y[j]) - r
    t = np.clip(-(r * d).sum(1) / np.maximum((d * d).sum(1), 1e-24), 0, 1)
    return float(norm(r + d * t[:, None]).min())


def compressions(x, heavy):
    # Full heavy-atom list. Never drop a distant pair based on A's separation.
    i, j = heavy[np.array(np.triu_indices(len(heavy), 1))]
    d = norm(x[i] - x[j])
    keep = d > 0.22
    i, j, limit = i[keep], j[keep], np.minimum(0.24, d[keep])

    def score(y):
        loss = np.maximum(0.0, limit - norm(y[i] - y[j]))
        return float(np.square(loss / 0.025).sum()), float(loss.max(initial=0.0))

    return score


def unit_move(chain, ca, angles, distance, limit=0.46):
    y = align(chain.coords(angles), chain.x, ca)
    size = norm(y[ca[3:-3]] - chain.x[ca[3:-3]]).max()
    return angles * min(distance / max(0.001, size), limit / max(1e-9, abs(angles).max()))


def mode_step(chain, ca, direction, mode):
    """Elastic normal modes with the Cartesian metric on the chain interior."""
    m = elastic.root(chain, ca)
    p = chain.x[ca]
    v = np.cross(chain.u, p[:, None] - chain.x[chain.a])
    v *= (chain.depth[ca, None] > np.arange(len(chain.a)))[:, :, None]
    response = v.transpose(0, 2, 1).reshape(-1, len(chain.a)) @ m
    # Remove rigid drift before ranking displacements per elastic cost.
    basis = np.concatenate(
        (
            np.broadcast_to(np.eye(3), (len(p), 3, 3)),
            np.cross(np.eye(3), p[:, None] - p.mean(0)).transpose(0, 2, 1),
        ),
        axis=2,
    ).reshape(-1, 6)
    q = np.linalg.qr(basis)[0]
    response -= q @ (q.T @ response)
    u, _, vt = np.linalg.svd(response[9:-9], full_matrices=False)
    if direction is None:
        w = vt[mode].copy()
        # Fix the arbitrary SVD sign.
        if u[np.argmax(abs(u[:, mode])), mode] < 0:
            w *= -1.0
    else:
        w = vt[:8].T @ (u[:, :8].T @ direction)
    w /= max(np.linalg.norm(w), 1e-12)
    # Encourage a pack of compatible old openings and new closures.
    i, j = np.triu_indices(len(p), 4)
    r = norm(p[i] - p[j])
    near = (r > 0.64) & (r < 1.0) & (i >= 3) & (j < len(p) - 3)
    i, j, r = i[near], j[near], r[near]
    jac = np.einsum("ikd,id->ik", v[i] - v[j], (p[i] - p[j]) / r[:, None]) @ m
    sign = np.where(r < 0.8, 1.0, -1.0)
    gains = (jac @ w) * sign
    ids = np.concatenate([np.argsort(-np.where(sign == s, gains, -np.inf))[:3] for s in (-1, 1)])
    ids = ids[gains[ids] > 0.0]
    if len(ids):
        a = jac[ids]
        w += (
            0.5
            * a.T
            @ np.linalg.solve(a @ a.T + 0.002 * np.eye(len(ids)), 0.09 * sign[ids] - a @ w)
        )
    return unit_move(chain, ca, m @ w, 0.14, 0.20), len(ids)


def modal_walk(chain, axes, ca, mode):
    x, y = chain.x, chain.x
    direction, targets, shrinks, err = None, 0, 0, 0.0
    for _ in range(3):
        current = closure.Chain(y, axes, chain.bridges)
        theta, n = mode_step(current, ca, direction, mode)
        z, e, s = close(current, theta, ca)
        if s == 5:
            return x, 0.0, 5, targets, True
        z = align(z, x, ca)
        direction = (z[ca[3:-3]] - y[ca[3:-3]]).ravel()
        y = z
        err, shrinks, targets = max(err, e), shrinks + s, targets + n
    return y, err, shrinks, targets, False


def rotate_side(y, side, angle):
    a, b, idx = side
    u = (y[b] - y[a]) / norm(y[b] - y[a])
    v = y[idx] - y[a]
    y[idx] += np.sin(angle) * np.cross(u, v) + (1 - np.cos(angle)) * ((v @ u)[:, None] * u - v)


def generate(top, chain, axes, ca, heavy, seed):
    x = chain.x
    rng = np.random.default_rng(seed)
    check = compressions(x, heavy)
    backbone, chiral, side = indices(top)
    original = orientation(x, chiral)
    rid = np.array([a[0] for a in axes])
    p = x[ca]
    i, j = np.triu_indices(len(ca), 4)
    native = norm(p[i] - p[j]) < 0.8
    # Sparse interfaces among cuts leaving at least 20% of the chain on either side.
    cuts = np.arange(len(ca) // 5, len(ca) - len(ca) // 5)
    counts = np.array([np.count_nonzero(native & (i < c) & (j >= c)) for c in cuts])
    hinges = cuts[np.argsort(counts, kind="stable")[:8]]
    xyz, info, bad, worst = [], [], [], []

    def add(y, method, err, shrinks, fallback, targets=0, pivot=None, nchi=0):
        cost, peak = check(y)
        gap = swept(x[backbone], y[backbone])
        reason = ""
        if gap < 0.19 or norm(np.diff(y[backbone], axis=0)).max() > 0.18:
            reason = "backbone_screen"
        if np.any(orientation(y, chiral) * original <= 0):
            reason = "chirality"
        info.append(
            dict(
                method=method,
                closure_nm=err,
                shrinks=shrinks,
                fallback=fallback,
                targets=targets,
                reason=reason,
                swept_nm=gap,
                pivot=pivot,
                side_rotations=nchi,
            )
        )
        xyz.append(y)
        bad.append(cost)
        worst.append(peak)

    for theta in elastic.draw(chain, ca, rng, 12):
        for sign in (1, -1):
            y, _, err, s, it = chain.solve(sign * theta, ca)
            add(y, "local", err, s, it < 0)
    for th, targets in crossing.motions(chain, ca, rng, 8):
        y, _, err, s, it = chain.solve(th, ca)
        add(y, "crossing", err, s, it < 0, len(targets))
    for method, n in [("hinge", 12), ("multiscale", 12), ("random", 8)]:
        for _ in range(n):
            pivot = int(rng.choice(hinges if method != "random" else cuts))
            angle = np.zeros(len(axes))
            if method == "random":
                angle = 0.035 * rng.standard_normal(len(axes))
            else:
                # Rigid flanks, an internal pivot, and a closure correction for links.
                axis = rng.choice(np.flatnonzero(rid == pivot))
                angle[axis] = rng.choice([-1.0, 1.0])
                if method == "multiscale":
                    angle += (
                        0.14
                        * rng.normal(size=len(axes))
                        * np.exp(-0.5 * ((rid - pivot) / 2.5) ** 2)
                    )
            theta = unit_move(chain, ca, chain.project @ angle, rng.uniform(0.32, 0.59))
            y, e, s = close(chain, theta, ca)
            nchi = 0
            if method == "multiscale" and s != 5:
                for h in rng.choice(len(side), min(3, len(side)), replace=False):
                    rotate_side(y, side[h], rng.uniform(-0.32, 0.32))
                    nchi += 1
            add(y, method, e, s, s == 5, pivot=None if method == "random" else pivot + 1, nchi=nchi)
    for m in rng.choice(16, 12, replace=False):
        y, e, s, n, fallback = modal_walk(chain, axes, ca, int(m))
        add(y, "modal", e, s, fallback, n)
    return dict(xyz=np.stack(xyz), info=info, bad=np.array(bad), worst=np.array(worst))
