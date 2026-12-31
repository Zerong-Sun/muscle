"""One domain per interpreter. No force-field evaluation or held-out trajectory labels."""

# ruff: noqa: E402, I001
from time import perf_counter

BEGIN = perf_counter()
import hashlib
import json
import sys
import zipfile
from pathlib import Path

import numpy as np
from scipy.optimize import minimize
from topology29 import DOMAINS, F, HERE, chain
import motion26
import events25

SEED = 2026123129
BLEND = (0.25, 0.75)
SCALE = (0.85, 1.25)
FRAC = np.linspace(0.0, 1.0, 5)


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def record(path, data):
    with path.open("x") as f:
        json.dump(data, f, indent=2, allow_nan=False)
        f.write("\n")


def archive(path, **fields):
    with path.open("xb") as f:
        np.savez_compressed(f, **fields)
    with np.load(path) as z:
        for k, value in fields.items():
            np.testing.assert_array_equal(z[k], value)
    return digest(path)


def development(domain, size):
    path = F / "internal/data" / (domain + ".npz")
    with zipfile.ZipFile(path) as f, f.open("refs.npy") as stream:
        assert np.lib.format.read_magic(stream) == (1, 0)
        shape, order, dtype = np.lib.format.read_array_header_1_0(stream)
        assert not order and shape == (5, 400, size, 3)
        data = stream.read(2 * 400 * size * 3 * dtype.itemsize)
    return np.frombuffer(data, dtype=dtype).reshape(2, 400, size, 3), hashlib.sha256(
        data
    ).hexdigest()


def fit(domain, c):
    x = c.x[c.ca]
    dev, source = development(domain, len(x))
    p = c.base.local + 1
    d = events25.distances(dev, p)
    state = events25.labels(d)
    xyz = motion26.fit_to(dev.astype(float), x)[0]
    means = []
    local = []
    counts = []
    for target in [1, -1]:
        which = state == target
        counts.append(which.sum(1).tolist())
        assert which.any(1).all()
        means.append([x[z].mean(0) for x, z in zip(xyz, which, strict=True)])
        local.append([x[z].mean(0) for x, z in zip(d, which, strict=True)])
    means = np.array(means)
    da, db = (means[0] - means[1]).reshape(2, -1)
    cosine = float((da @ db) / (np.linalg.norm(da) * np.linalg.norm(db)))
    meta = dict(
        pairs=p.tolist(),
        source=source,
        counts=counts,
        contrast_cosine=cosine,
        source_geometry=c.check(c.x),
        n_axes=c.n,
        ss=c.base.ss.tolist(),
    )
    return means, np.array(local), meta


def extra(g, x, pairs, res, w):
    if not len(pairs):
        return 0.0
    i, j = pairs.T
    d = x[i] - x[j]
    vec = (w * res / np.maximum(np.linalg.norm(d, axis=1), 1.0e-10))[:, None] * d
    np.add.at(g, i, vec)
    np.add.at(g, j, -vec)
    return 0.5 * w * (res @ res)


def objective(theta, c, goal, ideal, prior):
    loss = 0.5 * c.reg @ ((theta - prior) ** 2)
    grad = c.reg * (theta - prior)
    for frac, weight in ((1.0, 1.0), (0.75, 0.35), (0.5, 0.35)):
        x = c.map(frac * theta)
        val, g = c.interaction(x, 0.0, False)
        val += extra(g, x, c.base.closure, c.residual(x), 3200.0)
        if frac == 1:
            mapped, rot = motion26.fit_to(x[c.ca], goal)
            err = mapped - goal
            val += 0.5 * 18.0 * np.sum(err**2)
            g[c.ca] += 18.0 * err @ rot.T
            pairs = c.base.targets
            val += extra(g, x, pairs, c.base.dist(x, pairs) - ideal, 320.0)
        loss += weight * val
        grad += weight * frac * c.adjoint(x, g)
    return loss, grad


def generate(out, domain, arm):
    assert arm in ("main", "control")
    out.mkdir(parents=True, exist_ok=False)
    c = chain(domain)
    means, local, meta = fit(domain, c)
    seed = SEED + DOMAINS.index(domain)
    prior = np.random.default_rng(seed).standard_normal(c.n) * np.select(
        [c.kind == "backbone", c.kind == "chi"], [0.065, 0.15], 0.25
    )
    fit_done = perf_counter()
    x = c.x[c.ca]
    rows = []
    paths = []
    angles = []
    raw = []
    timings = np.zeros(3)
    for k, target in enumerate((1, -1)):
        for blend, w in enumerate(BLEND):
            theta = np.zeros(c.n)
            weights = np.array([1.0 - w, w])
            center = np.einsum("i,ijk->jk", weights, means[k])
            local_target = weights @ local[k]
            for strength, s in enumerate(SCALE):
                tick = perf_counter()
                goal = x + s * (center - x) if arm == "main" else x
                ref = c.base.dist(c.x, c.base.targets)
                ideal = ref + s * (local_target - ref)
                ideal = np.maximum(ideal, 0.965) if target == 1 else np.clip(ideal, 0.53, 0.675)
                result = minimize(
                    objective,
                    theta,
                    args=(c, goal, ideal, prior),
                    jac=True,
                    method="L-BFGS-B",
                    bounds=list(zip(-c.bound, c.bound, strict=True)),
                    options={"maxiter": 215, "ftol": 1.0e-9},
                )
                u = perf_counter()
                nodes, iters = zip(*(c.project(f * result.x) for f in FRAC), strict=True)
                theta = nodes[-1]
                path = np.stack([c.map(t) for t in nodes])
                v = perf_counter()
                checks = [c.check(p) for p in path]
                end = checks[-1]
                endpoint = int(events25.labels(np.array(end["dist_nm"])))
                valid = all(p["ok"] for p in checks)
                keep = float(np.mean(c.base.dist(path[-1], c.base.native) <= 0.95))
                rows.append(
                    dict(
                        id=len(rows),
                        target=target,
                        blend=blend,
                        strength=strength,
                        weights=weights.tolist(),
                        scale=s,
                        ideal_nm=ideal.tolist(),
                        valid=valid,
                        native=keep,
                        endpoint=endpoint,
                        local=bool(endpoint == target),
                        nodes=checks,
                        iterations=result.nit,
                        success=bool(result.success),
                        message=str(result.message),
                        loss=float(result.fun),
                        project_iterations=list(iters),
                    )
                )
                raw.append(result.x)
                paths.append(path)
                angles.append(nodes)
                timings += [u - tick, v - u, perf_counter() - v]
    paths = np.array(paths)
    ids = np.arange(8)
    kwargs = {
        name: np.array([r[name] for r in rows])
        for name in ("valid", "target", "blend", "strength", "weights", "scale")
    }
    hpath = archive(
        out / "paths.npz",
        paths=paths,
        angles=angles,
        raw=raw,
        prior=prior,
        means=means,
        local=local,
        ca=c.ca,
        axes=c.pairs,
        kinds=c.kind,
    )
    record(out / "geometry.json", dict(**meta, rows=rows))
    sha = archive(out / "pool.npz", ids=ids, starts=paths[:, -1], ca=c.ca, **kwargs)
    receipt = dict(
        domain=domain,
        arm=arm,
        seed=seed,
        units="nm",
        sha256=sha,
        paths_sha=hpath,
        selected=ids[kwargs["valid"]].tolist(),
        geometry_sha=digest(out / "geometry.json"),
        prepare_s=fit_done - BEGIN,
        generation_s=float(sum(timings[:2])),
        projection_in_generation_s=float(timings[1]),
        screen_s=float(timings[2]),
        correction_s=0.0,
        files_sha=digest(HERE / "protocol.sha256"),
    )
    elapsed = perf_counter() - BEGIN
    receipt.update(
        total_s=elapsed, archive_other_s=float(elapsed - (fit_done - BEGIN) - sum(timings))
    )
    record(out / "pool.tmp", receipt)
    (out / "pool.tmp").rename(out / "pool.json")
    print(domain, receipt["selected"], [r["endpoint"] for r in rows], elapsed, flush=True)


if __name__ == "__main__":
    generate(Path(sys.argv[1]), sys.argv[2], sys.argv[3])
