"""Compact, antisymmetric drive derived from two public development replicas."""

import hashlib
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
DOMAINS = ("1e8rA00", "1ha8A00", "1kwgA03")
N = 16
L = 12
DT = 0.001
RT = 0.00831446261815324 * 320
SEED = 2026123120
INTERNAL = ROOT.parent / "internal"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def geometry(name):
    with np.load(ROOT.parent / "b2/v1/inputs" / (name + ".npz")) as z:
        a = z["x0"]
        ca = z["ca"]
    pairs = np.array(json.loads((ROOT / "v25/results" / (name + ".json")).read_text())["pairs"]) - 1
    return a, ca, pairs


def distances(ca, pairs):
    i, j = pairs.T
    return np.linalg.norm(ca[..., i, :] - ca[..., j, :], axis=-1)


def label(d):
    return (d >= 0.83).all(-1).astype(int) - (d < 0.77).all(-1).astype(int)


def field(name):
    a, ca, pairs = geometry(name)
    with np.load(INTERNAL / "data" / (name + ".npz")) as z:
        dev = z["refs"][:2].astype(float)
    state = label(distances(dev, pairs))
    b = a[ca] - a[ca].mean(0)
    r = dev - dev.mean(-2, keepdims=True)
    u, _, v = np.linalg.svd(r.swapaxes(-2, -1) @ b)
    u[..., :, -1] *= np.linalg.det(u @ v)[..., None]
    aligned = r @ (u @ v)
    delta = np.array(
        [x[s == 1].mean(0) - x[s == -1].mean(0) for x, s in zip(aligned, state, strict=True)]
    )
    prod = np.prod(np.linalg.norm(delta, axis=-1), axis=0)
    cos = (delta[0] * delta[1]).sum(-1) / np.maximum(prod, 1.0e-14)
    robust = delta.mean(0) * np.clip(cos, 0.0, 1.0)[:, None]
    smooth = np.pad(robust, ((1, 1), (0, 0)), mode="edge")
    return delta, cos, (smooth[:-2] + 2 * smooth[1:-1] + smooth[2:]) / 4


def per_atom(smooth, resid, mass):
    u = smooth[np.clip(resid - 1, 0, len(smooth) - 1)]
    u -= np.average(u, axis=0, weights=mass)
    norms = np.linalg.norm(u, axis=1)
    rms = np.sqrt(np.average(norms**2, weights=mass))
    if not rms > 1e-9:
        raise ValueError("no shared direction")
    return u * min(1.0, 0.024 / rms, 0.16 / norms.max())


def waveform():
    t = (np.arange(N) + 0.5) / N
    wave = np.sin(2 * np.pi * t)
    wave[N // 2 :] = -wave[: N // 2][::-1]
    return wave / ((L * DT) ** 2 * (wave @ (N - np.arange(N) - 0.5)))


def plus(d):
    return 0.25 + 0.5 / (1.0 + np.exp((d.mean() - 0.80) / 0.07))


def choose(name, idx, d):
    rng = np.random.default_rng([SEED, DOMAINS.index(name), int(idx)])
    seed = int(rng.integers(1, 2147483647))
    return seed, 1 if rng.random() < plus(d) else -1, float(rng.random())


def prob(d, sign):
    return plus(d) if sign == 1 else 1.0 - plus(d)


def decision(d0, d1, sign, dh, u):
    q = prob(d0, sign) if sign else 0.5
    r = prob(d1, -sign) if sign else 0.5
    loga = min(0.0, -dh / RT + np.log(r / q))
    return q, r, loga, int(np.log(u) < loga)
