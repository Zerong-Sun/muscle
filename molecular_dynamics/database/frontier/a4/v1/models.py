"""Five starting-structure conditional generators. No reference file imports."""

from time import perf_counter, process_time

import numpy as np

ARMS = ("nearest", "geometry", "esm", "physics", "hybrid")
SEEDS = (17, 29, 43)
FRAMES = 32
SPRING = 400.0  # kJ mol^-1 nm^-2, fixed scale, not fitted to controls
RIDGE = 10.0


def rmsf(x, frames):
    """Least squares rigid alignment to the prepared start, then within-ensemble spread."""
    y = frames - frames.mean(axis=1, keepdims=True)
    u, _, v = np.linalg.svd(y.transpose(0, 2, 1) @ (x - x.mean(axis=0)))
    u[:, :, -1] *= np.sign(np.linalg.det(u @ v))[:, None]
    aligned = y @ (u @ v)
    return np.sqrt(aligned.var(axis=0).sum(axis=1))


def distances(x):
    return np.linalg.norm(x[:, None] - x[None, :], axis=-1)


def geometry(x):
    d = distances(x)
    k = np.arange(len(x))
    nonlocal_pair = np.abs(k[:, None] - k[None, :]) >= 4
    end = np.minimum(k, len(x) - 1 - k)
    return np.column_stack(
        [
            np.linalg.norm(x - x.mean(0), axis=1),
            end,
            np.exp(-end / 3),
            *[((d <= r) & nonlocal_pair).sum(1) for r in (0.6, 0.8, 1.0, 1.2)],
            np.pad(np.diag(d, 2), 1),
        ]
    )


def ridge(features, targets):
    """One coefficient vector per method. Statistics only see target keys."""
    ids = sorted(targets)
    x = np.vstack([features[d] for d in ids])
    y = np.log(np.maximum(np.concatenate([targets[d] for d in ids]), 1e-5))
    mean = x.mean(0)
    scale = np.maximum(x.std(0), 1e-6) * np.sqrt(x.shape[1])
    z = (x - mean) / scale
    w = z.T @ np.linalg.solve(z @ z.T + RIDGE * np.eye(len(z)), y - y.mean())
    return dict(mean=mean.tolist(), scale=scale.tolist(), weights=w.tolist(), bias=float(y.mean()))


def infer(model, x):
    z = (x - np.array(model["mean"])) / model["scale"]
    return np.exp(z @ model["weights"] + model["bias"])


def transfer(row, alignment, targets):
    d, t = row["domain"], row["nearest"]
    if d == t:
        return targets[t]
    p = next(p for p in alignment if {p["a"], p["b"]} == {d, t})
    a, b = p["alignment_a"], p["alignment_b"]
    if p["b"] == d:
        a, b = b, a
    mask = (np.array(list(a)) != "-") & (np.array(list(b)) != "-")
    dest = np.cumsum(np.array(list(a)) != "-") - 1
    src = np.cumsum(np.array(list(b)) != "-") - 1
    return np.interp(np.arange(dest[-1] + 1), dest[mask], targets[t][src[mask]])


def network(x):
    """Square root of the Kirchhoff pseudoinverse, suppress the translation mode."""
    edge = (distances(x) <= 0.7).astype(float)
    lap = np.diag(edge.sum(1)) - edge
    val, vec = np.linalg.eigh(lap)
    if val[1] < 1e-8:
        raise ValueError("disconnected network")
    v = vec[:, 1:]
    return (v / np.sqrt(val[1:])) @ v.T


def transform(arm, record, alignment, targets, models, x, emb, temp):
    if arm == "physics":
        return network(x) * np.sqrt(0.00831446261815324 * temp / SPRING)
    if arm == "nearest":
        sigma = transfer(record, alignment, targets)
    elif arm == "esm":
        sigma = infer(models["esm"], emb)
    elif arm in ("geometry", "hybrid"):
        sigma = infer(models["geometry"], geometry(x))
    else:
        raise ValueError(arm)
    sigma = np.clip(sigma, 0.01, 0.25) * np.sqrt(temp / (3 * 320))
    if arm == "hybrid":
        h = network(x)
        return h * (sigma / np.linalg.norm(h, axis=1))[:, None]
    return np.diag(sigma)


def sample(x, matrix, seed):
    noise = np.random.default_rng(seed).standard_normal((FRAMES, len(x), 3))
    y = x + matrix @ noise
    # Restore starting C-alpha bonds with symmetric even/odd projections.
    bond = np.linalg.norm(np.diff(x, axis=0), axis=-1)
    for _ in range(8):
        for k in (0, 1):
            first = y[:, k:-1:2]
            second = y[:, k + 1 :: 2]
            u = second - first
            delta = (
                0.5
                * (
                    1
                    - bond[None, k::2, None]
                    / np.maximum(np.linalg.norm(u, axis=-1, keepdims=True), 1e-12)
                )
                * u
            )
            first += delta
            second -= delta
    return y


def valid(frames):
    i, j = np.triu_indices(frames.shape[1], 1)
    dist = np.linalg.norm(frames[:, i] - frames[:, j], axis=-1)
    adjacent = dist[:, j == i + 1]
    return ((adjacent >= 0.27) & (adjacent <= 0.46)).all(axis=1) & (dist >= 0.25).all(axis=1)


def contacts(x):
    i, j = np.triu_indices(len(x), 4)
    d = distances(x)[i, j]
    keep = (d >= 0.65) & (d < 0.95)
    return i[keep], j[keep]


def probabilities(pair, frames):
    i, j = pair
    return (np.linalg.norm(frames[:, i] - frames[:, j], axis=-1) < 0.8).mean(axis=0)


def refusal(n_valid, n_pairs):
    if n_pairs < 3:
        return "insufficient_pairs"
    if n_valid < 0.9 * len(SEEDS) * FRAMES:
        return "invalid_geometry"
    return ""


def generate(index, alignment, starts, esm, fit):
    start, cpu = perf_counter(), process_time()
    targets = {d: rmsf(starts[d], xyz) for d, xyz in fit.items()}
    weights = {
        "geometry": ridge({d: geometry(starts[d]) for d in fit}, targets),
        "esm": ridge(esm, targets),
    }
    charges = [
        dict(
            domain="all",
            temperature_K=320,
            method="shared_train",
            wall_s=perf_counter() - start,
            cpu_s=process_time() - cpu,
        )
    ]
    frozen = []
    for r in index:
        d = r["domain"]
        x = starts[d]
        ij = contacts(x)
        for temp in (320,) if r["role"] == "train" else (320, 348):
            for arm in ARMS:
                start, cpu = perf_counter(), process_time()
                mat = transform(arm, r, alignment, targets, weights, x, esm[d], temp)
                runs = [sample(x, mat, s) for s in SEEDS]
                xyz = np.vstack(runs)
                n_ok = int(valid(xyz).sum())
                p = probabilities(ij, xyz)
                frozen.append(
                    dict(
                        domain=d,
                        temperature_K=temp,
                        method=arm,
                        confidence=np.maximum(p, 1 - p).mean(),
                        refusal=refusal(n_ok, len(p)),
                        valid_frames=n_ok,
                        pairs=len(p),
                        prob=p.tolist(),
                        rmsf_nm=rmsf(x, xyz).tolist(),
                        valid_by_seed=[int(valid(y).sum()) for y in runs],
                    )
                )
                charges.append(
                    dict(
                        domain=d,
                        temperature_K=temp,
                        method=arm,
                        wall_s=perf_counter() - start,
                        cpu_s=process_time() - cpu,
                    )
                )
    weights["nearest_rmsf_nm"] = {k: v.tolist() for k, v in targets.items()}
    weights["spring"] = SPRING
    weights["ridge"] = RIDGE
    return weights, frozen, charges
