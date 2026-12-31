"""Compressed two-vector motion model with steric-aware branched inverse kinematics."""

import hashlib
import itertools
import json
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import minimize

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path[:0] = [str(ROOT / p) for p in ("v22", "v25", "v18", "v11")]
import branched22 as b  # noqa: E402
import collective as model  # noqa: E402
import events25 as event  # noqa: E402

SEED = 2026123126
BLENDS = (0.25, 0.50, 0.75)
EXTENT = (0.65, 0.85, 1.05, 1.25)


def fit_to(x, y):
    a = x - x.mean(-2, keepdims=True)
    target = y - y.mean(-2, keepdims=True)
    u, _, vt = np.linalg.svd(a.swapaxes(-2, -1) @ target)
    u[..., :, -1] *= np.linalg.det(u @ vt)[..., None]
    return a @ (u @ vt) + y.mean(-2, keepdims=True), u @ vt


def fields(x, dev):
    assert dev.shape == (2, 400, 56, 3)
    s = model.states(dev)
    aligned, _ = fit_to(dev.astype(float), x)
    return np.stack(
        [r[z == 1].mean(0) - r[z == -1].mean(0) for r, z in zip(aligned, s, strict=True)]
    )


def objective(theta, chain, target, prior):
    loss = 0.5 * chain.reg @ ((theta - prior) ** 2)
    gradient = chain.reg * (theta - prior)
    ca = chain.ca
    for frac, weight in [(1.0, 1.0), (0.75, 0.35), (0.5, 0.35)]:
        x = chain.map(theta * frac)
        pen, g = chain.interaction(x, 0.0, False)
        if frac == 1:
            mapped, rt = fit_to(x[ca], target)
            err = mapped - target
            pen += 0.5 * 12.0 * (err * err).sum()
            g[ca] += 12.0 * err @ rt.T
            i, j = model.v.PAIRS.T
            a, z = ca[i], ca[j]
            diff = x[a] - x[z]
            d = np.linalg.norm(diff, axis=1)
            ideal = np.maximum(np.linalg.norm(target[i] - target[j], axis=1), 0.97)
            pen += 0.5 * 80.0 * np.sum((d - ideal) ** 2)
            v = (80.0 * (d - ideal) / d)[:, None] * diff
            np.add.at(g, a, v)
            np.add.at(g, z, -v)
        gradient += weight * frac * chain.adjoint(x, g)
        loss += weight * pen
    return loss, gradient


def allocation(stats):
    groups = list(itertools.combinations(range(4), 2))
    designs = np.array(
        [
            [4 * i + j for i, row in enumerate(option) for j in row]
            for option in itertools.product(groups, repeat=3)
            if len(set(itertools.chain.from_iterable(option))) == 4
        ]
    )
    mask = np.zeros((len(designs), 12))
    mask[np.arange(len(mask))[:, None], designs] = 1
    score = mask @ np.array([r["utility"] for r in stats])
    w = np.exp(score - score.max())
    probs = 0.25 / len(w) + 0.75 * w / w.sum()
    marginal = probs @ mask
    idx = int(np.random.default_rng(SEED).choice(len(w), p=probs))
    picks = designs[idx].tolist()
    accepted = []
    for i, r in enumerate(stats):
        r.update(id=i, p=float(marginal[i]), pick=i in picks)
        if r["pick"] and r["ok"]:
            accepted.append(i)
    return dict(
        selected=accepted,
        allocated=picks,
        designs=designs.tolist(),
        odds=probs.tolist(),
        draw=idx,
        records=stats,
    )


def generate(out):
    c = b.Joint()
    x = c.x[c.ca]
    dev = event.load_refs("1gcyA02")[:2]
    basis = fields(x, dev)
    forecast = event.fit("1gcyA02", dev, (model.v.PAIRS + 1).tolist())
    rng = np.random.default_rng(SEED + 100)
    records = []
    paths = []
    angles = []
    for w in BLENDS:
        theta = np.zeros(c.n)
        prior = rng.standard_normal(c.n) * np.select(
            [c.kind == "backbone", c.kind == "chi"], [0.065, 0.15], 0.25
        )
        for strength in EXTENT:
            aim = x + strength * ((1 - w) * basis[0] + w * basis[1])
            result = minimize(
                objective,
                theta,
                jac=True,
                args=(c, aim, prior),
                bounds=list(zip(-c.bound, c.bound, strict=True)),
                method="L-BFGS-B",
                options={"maxiter": 180, "ftol": 1e-9},
            )
            theta = result.x
            path = np.array([c.map(s * theta) for s in np.linspace(0, 1, 5)])
            gates = [c.check(a) for a in path]
            y = path[-1]
            keep = float((c.base.dist(y, c.base.native) <= 0.95).mean())
            ok = all(n["ok"] for n in gates)
            q = 1 / (1 + np.exp(-((gates[-1]["min_nm"] - 0.83) / 0.065)))
            utility = 2 * q * keep + 4 * q * (1 - q) + float(ok) * 4.0
            records.append(
                dict(
                    weight=w,
                    strength=strength,
                    loss=float(result.fun),
                    iterations=int(result.nit),
                    converged=bool(result.success),
                    nodes=gates,
                    ok=ok,
                    native=keep,
                    utility=float(utility),
                    forecast=event.predict_ca(forecast, y[c.ca]),
                )
            )
            paths.append(path)
            angles.append(theta)
    np.savez_compressed(out / "pool.npz", paths=paths, angles=angles, basis=basis, ca=c.ca)
    meta = allocation(records)
    meta.update(
        dev_sha=hashlib.sha256(dev.tobytes()).hexdigest(),
        pool_sha=hashlib.sha256((out / "pool.npz").read_bytes()).hexdigest(),
    )
    (out / "allocation.json").write_text(json.dumps(meta, indent=2, allow_nan=False) + "\n")
    print(meta["selected"])


if __name__ == "__main__":
    generate(Path(sys.argv[1]))
