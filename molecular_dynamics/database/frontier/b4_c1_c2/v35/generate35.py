"""Constrained multi-start local inverse kinematics for the 1ha8A00 closed side."""

# ruff: noqa: E402, I001
from time import perf_counter

BEGIN = perf_counter()
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "v29"))
import generate29 as gen
from scipy.optimize import minimize

DOMAIN = "1ha8A00"
SEED = 2026123135
# In degrees: coupled 30 phi/psi, 31 phi/psi, 32 psi changes relative to A.
STARTS = np.array(
    [
        [0, 0, 0, 0, 0],
        [28, -99, 58, -51, -17],
        [128, -88, 60, -48, 2],
        [138, -97, 3, 97, 100],
        [-82, 60, 54, -46, -20],
        [50, -35, -70, 65, 85],
    ],
    float,
)
WIDE = np.array([0.98, 0.98, 1.4, 1.4, 3.14, 3.14, 1.55, 2.65, 2.45, 1.5, 1.5, 1.0, 1.0])


def build():
    c = gen.chain(DOMAIN)
    names = [c.labels[i] for i in c.pairs[57:62, 0]]
    assert names == ["360.GLY30.N", "362.GLY30.CA", "367.TYR31.N", "369.TYR31.CA", "392.PRO32.CA"]
    c.bound[53:66] = WIDE
    c.reg[53:66] = 0.45
    return c


def objective(q, c, goal, ideal, prior, closure, local, avoid, trust):
    x = c.map(q)
    loss, g = c.interaction(x, 0.0, False)
    loss *= avoid
    g *= avoid
    loss += gen.extra(g, x, c.base.closure, c.residual(x), closure)
    mapped, rot = gen.motion26.fit_to(x[c.ca], goal)
    err = mapped - goal
    loss += 9.0 * (err**2).sum()
    g[c.ca] += 18.0 * err @ rot.T
    loss += gen.extra(g, x, c.base.targets, c.base.dist(x, c.base.targets) - ideal, local)
    diff = q - prior
    loss += 0.5 * trust * c.reg @ (diff**2)
    return loss, c.adjoint(x, g) + trust * c.reg * diff


def solve(c, q, args, n):
    res = minimize(
        objective,
        q,
        args=(c, *args),
        method="L-BFGS-B",
        jac=True,
        bounds=list(zip(-c.bound, c.bound, strict=True)),
        options={"maxiter": n, "maxcor": 25, "ftol": 1.0e-10},
    )
    return res.x, dict(success=bool(res.success), n=int(res.nit), loss=float(res.fun))


def attempt(c, start, goal, ideal, prior):
    tick = perf_counter()
    q = np.zeros(c.n)
    q[57:62] = np.radians(start)
    q, r0 = solve(c, q, (goal, ideal, prior, 35.0, 380.0, 0.005, 1.0), 170)
    q, r1 = solve(c, q, (goal, ideal, prior, 700.0, 720.0, 0.16, 1.0), 260)
    q, r2 = solve(c, q, (goal, ideal, prior, 4000.0, 900.0, 1.0, 1.0), 400)
    q, it = c.project(q)
    node = c.map(q)
    path = [c.x]
    angles = [np.zeros(c.n)]
    inner = []
    for f in (0.25, 0.5, 0.75):
        anchor = f * q
        approx = c.map(anchor)[c.ca]
        bridge = c.base.dist(c.x, c.base.targets) * (1.0 - f) + ideal * f
        a, r = solve(c, anchor, (approx, bridge, anchor, 3000.0, 120.0, 1.0, 22.0), 185)
        a, steps = c.project(a)
        inner.append(dict(**r, projection=steps))
        angles.append(a)
        path.append(c.map(a))
    angles.append(q)
    path.append(node)
    ready = perf_counter()
    checks = [c.check(x) for x in path]
    geometric = all(z["ok"] for z in checks)
    closed = checks[-1]["max_nm"] < 0.77
    valid = geometric and closed
    final = objective(q, c, goal, ideal, prior, 4000.0, 900.0, 1.0, 1.0)[0]
    rank = (not valid, not geometric, max(checks[-1]["max_nm"] - 0.77, 0.0), final)
    return (
        rank,
        np.array(path),
        np.array(angles),
        dict(
            valid=valid,
            geometric=geometric,
            closed=closed,
            loss=float(final),
            steps=it,
            nodes=checks,
            solver=[r0, r1, r2],
            inner=inner,
            generation_s=ready - tick,
            screen_s=perf_counter() - ready,
        ),
    )


def run(out):
    out.mkdir(parents=True, exist_ok=False)
    c = build()
    means, local, source = gen.fit(DOMAIN, c)
    prior = np.random.default_rng(SEED).standard_normal(c.n) * np.select(
        [c.kind == "backbone", c.kind == "chi"], [0.065, 0.15], 0.25
    )
    prior[53:66] = 0.0
    x = c.x[c.ca]
    d0 = c.base.dist(c.x, c.base.targets)
    prepared = perf_counter()
    all_rows = []
    paths = []
    angles = []
    chosen = []
    for b, w in enumerate(gen.BLEND):
        weights = np.array([1 - w, w])
        for j, s in enumerate(gen.SCALE):
            idx = 2 * b + j
            goal = x + s * (np.einsum("i,ijk->jk", weights, means[1]) - x)
            ideal = np.clip(d0 + s * (weights @ local[1] - d0), 0.56, 0.65)
            result = []
            for index, start in enumerate(STARTS):
                rank, path, theta, info = attempt(c, start, goal, ideal, prior)
                result.append((rank, len(all_rows)))
                paths.append(path)
                angles.append(theta)
                all_rows.append(
                    dict(
                        id=idx,
                        start=index,
                        blend=b,
                        strength=j,
                        scale=s,
                        weights=weights.tolist(),
                        ideal=ideal.tolist(),
                        **info,
                    )
                )
                print(
                    idx,
                    index,
                    info["geometric"],
                    np.round(info["nodes"][-1]["dist_nm"], 3),
                    flush=True,
                )
            chosen.append(min(result)[1])
    rows = [all_rows[i] for i in chosen]
    kwargs = {
        k: np.array([r[k] for r in rows])
        for k in ("valid", "blend", "strength", "scale", "weights")
    }
    origin = gen.archive(
        out / "attempts.npz",
        paths=paths,
        angles=angles,
        means=means,
        local=local,
        prior=prior,
        axes=c.pairs,
        chosen=chosen,
    )
    gen.record(out / "geometry.json", dict(**source, all_rows=all_rows, chosen=chosen))
    sha = gen.archive(
        out / "pool.npz",
        ids=np.arange(4),
        target=-np.ones(4, int),
        ca=c.ca,
        starts=np.asarray(paths)[chosen, -1],
        **kwargs,
    )
    generation = sum(r["generation_s"] for r in all_rows)
    screen = sum(r["screen_s"] for r in all_rows)
    meta = dict(
        domain=DOMAIN,
        sha256=sha,
        paths_sha=origin,
        geometry_sha=gen.digest(out / "geometry.json"),
        protocol_sha=gen.digest(HERE / "protocol.sha256"),
        seed=SEED,
        units="nm",
        selected=np.flatnonzero(kwargs["valid"]).tolist(),
        prepare_s=prepared - BEGIN,
        generation_s=generation,
        screen_s=screen,
        correction_s=0.0,
    )
    elapsed = perf_counter() - BEGIN
    meta.update(total_s=elapsed, archive_other_s=elapsed - (prepared - BEGIN) - generation - screen)
    gen.record(out / "pool.tmp", meta)
    (out / "pool.tmp").rename(out / "pool.json")
    print(meta)


if __name__ == "__main__":
    run(Path(sys.argv[1]) / DOMAIN)
