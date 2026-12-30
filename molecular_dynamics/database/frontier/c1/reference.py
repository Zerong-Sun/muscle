"""Independent analytic answers, volume test and bidirectional flux integration."""
import math

import numpy as np
from scipy.special import ndtr

from kernels import BETAS, CHAINS, METHODS, SYSTEMS, jac, logq, logscore, position, rough


def answer(m):
    pb = .25 * ndtr(m) + .75 * ndtr(-m)
    tail = ndtr(-1) + ndtr(-2 * m - 1)
    mean = (-.5 * m + .8 * (1 - math.exp(-.125) * math.cos(.5 * m))) / (m + 1)
    return np.array([pb, tail, mean])


def mix(z, m, right=.25, width=1.):
    def gaussian(v):
        return np.exp(-.5 * (v / width) ** 2) / (np.sqrt(2 * np.pi) * width)
    return right * gaussian(z - m) + (1 - right) * gaussian(z + m)


def flow(z, m, method, beta=1.):
    """Quadrature of forward and reverse proposal densities, including rejections."""
    dz = z[1] - z[0]
    density = mix(z, m) ** beta * jac(z) ** (1 - beta)
    mass = density / density.sum()
    local = method in ("local", "bridge")
    if local:
        score = np.log(density)
        scale = 2 / np.sqrt(beta)
    else:
        score = logscore("screen_only" if method == "delayed" else method, z, m)
        prop = mix(z, m, .08, 1.12)
        resid = np.log(mix(z, m)) - rough(z, m)
    imbalance = accepted = ab = ba = proposed = 0.
    residual_max = 0.
    for i in range(0, len(z), 64):
        s = slice(i, i + 64)
        if local:
            q = qr = np.exp(-.5 * ((z - z[s, None]) / scale) ** 2) / (
                scale * math.sqrt(2 * math.pi))
        else:
            q, qr = prop, prop[s, None]
        diff = score - score[s, None]
        af, ar = np.minimum(diff, 0.), np.minimum(-diff, 0.)
        if method == "delayed":
            delta = resid - resid[s, None]
            af += np.minimum(delta, 0.)
            ar += np.minimum(-delta, 0.)
        f = mass[s, None] * q * dz
        r = mass * qr * dz
        forward = f * np.exp(af)
        reverse = r * np.exp(ar)
        gap = np.abs(forward - reverse)
        residual_max = max(residual_max, gap.max())
        imbalance += gap.sum() / 2
        accepted += forward.sum()
        ab += forward[(z[s, None] < 0) & (z >= 0)].sum()
        ba += forward[(z[s, None] >= 0) & (z < 0)].sum()
        proposed += np.minimum(f, r).sum()
    return dict(m=m, method=method, beta=beta, proposal_overlap=proposed, accepted=accepted,
                ab=ab, ba=ba, total_imbalance=imbalance, max_gap=residual_max,
                reversible=int(imbalance <= 1e-10))


def audit():
    results, overlaps, validation = [], [], []
    for m in SYSTEMS:
        z = np.linspace(-20, 20, 1601)[:-1] + .0125
        p = mix(z, m)
        phys = p / jac(z)
        h = 1e-5
        fd = (position(z + h) - position(z - h)) / (2 * h)
        reference = answer(m)
        check = np.array([p[z >= 0].sum(), p[np.abs(z) >= m+1].sum(),
                          p @ position(z) / (m + 1)]) * .025
        volume = np.sum(phys * jac(z)) * .025
        err = np.abs(check - reference)
        assert np.abs(fd - jac(z)).max() < 1e-8 and abs(volume - 1) < 1e-12
        assert np.all(err < [1e-5, 1e-5, 1e-12])
        validation.append(dict(m=m, pb=reference[0], tail=reference[1], xavg=reference[2],
                               grid_pb_abs=err[0], grid_tail_abs=err[1], grid_x_abs=err[2],
                               jac_min=jac(z).min(), jac_fd_max=np.abs(fd - jac(z)).max(),
                               integral=volume))
        for method in METHODS:
            if method in CHAINS:
                results.append(flow(z, m, method))
            elif method == "bridge":
                results.extend(flow(z, m, method, beta) for beta in BETAS[:-1])
            if method == "missing":
                q = np.where(z < 0, p / (1 - reference[0]), 0.)
                lost = reference[0]
            else:
                q = mix(z, m, {"thin": .001, "balanced": .5}.get(method, .08), 1.12)
                lost = 0.
            stationary = {"no_reverse": phys * q, "no_jac": phys, "screen_only": np.exp(rough(z, m)),
                          "missing": q}.get(method, p)
            overlaps.append(dict(m=m, method=method, proposal_overlap=np.minimum(p, q).sum() * .025,
                                 proposal_pb=.025 * q[z >= 0].sum(), missing_mass=lost,
                                 predicted_pb=stationary[z >= 0].sum() / stationary.sum()))
        assert np.allclose(np.exp(logq(z, m)), mix(z, m, .08, 1.12), rtol=1e-12, atol=0)
    for r in results:
        assert r["reversible"] == (r["method"] not in ("no_reverse", "no_jac", "screen_only"))
    return validation, results, overlaps
