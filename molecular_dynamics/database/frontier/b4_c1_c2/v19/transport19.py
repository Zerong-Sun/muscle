"""Pathwise reversible transports on disjoint heavy atom/H groups."""

from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
V18 = HERE.parent / "v18/results"
SCALES = (0.01, 1.0)
RT = 0.00831446261815324 * 320
SEED = 2026123119


def proper(matrix):
    u, _, vh = np.linalg.svd(matrix)
    u[..., :, -1] *= np.linalg.det(u @ vh)[..., None]
    return u @ vh


def maps(a, bank, owner):
    h = np.flatnonzero(owner != np.arange(len(a)))
    group = owner[h]
    v = a[h] - a[group]
    R = []
    D = []
    for b in bank:
        w = b[h] - b[group]
        m = np.tile(1e-10 * np.eye(3), (len(a), 1, 1))
        np.add.at(m, group, w[:, :, None] * v[:, None, :])
        R.append(proper(m)[owner])
        D.append((b - a)[owner])
    rot = np.array(R)
    return np.stack([proper((1 - s) * np.eye(3) + s * rot) for s in SCALES]), np.array(D)


def transform(x, owner, R, D, scale, sign):
    if sign not in (1, -1):
        raise ValueError("invalid direction")
    mat = R if sign == 1 else R.transpose(0, 2, 1)
    return x[owner] + sign * scale * D + np.einsum("ijk,ik->ij", mat, x - x[owner])


def proposal(x, ca, anchors):
    d2 = ((anchors[:, ca] - x[ca]) ** 2).sum(2).mean(1)
    logit = -np.stack([np.full(len(d2) - 1, d2[0]), d2[1:]], 1) / (2 * 0.12**2)
    w = np.exp(logit - logit.max())
    return 0.10 / w.size + 0.90 * w / w.sum()


def state(x, ca):
    d = np.linalg.norm(x[ca[[24, 25, 27]]] - x[ca[50]], axis=-1)
    return int(np.all(d >= 0.83)) - int(np.all(d < 0.77))


def ratio(e, f, q, r):
    if not (np.isfinite([e, f, q, r]).all() and 0 < q <= 1 and 0 < r <= 1):
        raise ValueError("invalid energy or selection")
    return min(0.0, (e - f) / RT + np.log(r) - np.log(q))


def evaluate(bundle, e0, energies):
    ca, owner, bonds, anchors, inputs = [
        bundle[k] for k in ("ca", "owner", "bonds", "anchors", "inputs")
    ]
    R, D = maps(anchors[0], anchors[1:], owner)
    rng = np.random.default_rng(SEED)
    rows = []
    selected = []
    per_frame = []
    i, j = bonds.T
    for t, x in enumerate(inputs):
        s0 = state(x, ca)
        q = proposal(x, ca, anchors)
        choice = int(rng.choice(2 * q.size, p=np.tile(q.ravel() / 2, 2)))
        u = rng.random()
        lab = "direct" if t < 16 else "deep" if t < 32 else "anchor"
        xr = None
        for si, scale in enumerate(SCALES):
            log_cross = []
            log_acc = []
            cross = 0.0
            for k, di in np.ndindex(q.shape):
                sign = 1 - 2 * di
                y = transform(x, owner, R[si, k], D[k], scale, sign)
                back = transform(y, owner, R[si, k], D[k], scale, -sign)
                reverse = proposal(y, ca, anchors)[k, 1 - di] / 2
                forward = q[k, di] / 2
                e = e0[t]
                f = energies[t, si, k, di]
                a = ratio(e, f, forward, reverse)
                b = ratio(f, e, reverse, forward)
                flow = -e / RT + np.log(forward) + a
                rev = -f / RT + np.log(reverse) + b
                s1 = state(y, ca)
                change = s0 * s1 == -1
                lw = np.log(q[k, di]) + a
                log_acc.append(lw)
                if change:
                    log_cross.append(lw)
                    cross += q[k, di]
                key = (si * len(D) + k) * 2 + di
                picked = key == choice
                ok = bool(picked and np.log(u) < a)
                if picked:
                    xr = y if ok else x
                error = abs(
                    np.linalg.norm(y[i] - y[j], axis=-1) - np.linalg.norm(x[i] - x[j], axis=-1)
                )
                rows.append(
                    dict(
                        frame=t,
                        arm=lab,
                        scale=scale,
                        channel=k,
                        direction=sign,
                        source=s0,
                        target=s1,
                        forward=forward,
                        reverse=reverse,
                        energy_kj_mol=e,
                        delta_kj_mol=f - e,
                        log_accept=a,
                        log_reverse_accept=b,
                        flow_error=abs(flow - rev) / max(1, abs(flow), abs(rev)),
                        inverse_nm=np.max(abs(x - back)),
                        constraint_nm=np.max(error),
                        pick=int(picked),
                        u=u if picked else "",
                        accept=int(ok),
                    )
                )
            per_frame.append(
                dict(
                    frame=t,
                    arm=lab,
                    source=s0,
                    scale=scale,
                    p_geometric=cross,
                    p_accept=np.exp(np.logaddexp.reduce(log_acc)),
                    log10_cross=np.logaddexp.reduce(log_cross) / np.log(10) if log_cross else "",
                )
            )
        assert xr is not None
        selected.append(xr)
    return rows, per_frame, np.stack(selected)
