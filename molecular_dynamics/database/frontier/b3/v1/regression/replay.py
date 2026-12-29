"""B3 offline paired-trajectory regression. Read-only by default. Distances in nm."""

import argparse
import csv
import hashlib
import json
import os
import platform
import re
import tempfile
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
INTERNAL = HERE.parents[2] / "internal/results"
STOCK = HERE.parents[4] / "gpu/results/v1"
ARCHIVE = HERE / "results/2026-12-29/r01"
SOURCE = INTERNAL / "conformations.npz"
LEDGER = INTERNAL / "controls.csv"
RADIUS = 0.10
FAR = 0.15
SPAN = 3


def rmsd(x, a):
    """Proper Kabsch alignment, including distinct translation for each frame."""
    x = x - x.mean(axis=-2, keepdims=True)
    a = a - a.mean(axis=-2, keepdims=True)
    u, _, vt = np.linalg.svd(x.swapaxes(-1, -2) @ a)
    u[..., -1] *= np.sign(np.linalg.det(u @ vt))[..., None]
    d = x @ (u @ vt) - a
    return np.sqrt((d * d).sum(axis=-1).mean(axis=-1))


def window(x, far, anchor=None):
    # A window satisfies both tests at all observed times. No interpolated frames.
    for k in range(len(x) - SPAN + 1):
        if not far[k : k + SPAN].all():
            continue
        reference = x[k] if anchor is None else anchor
        if rmsd(x[k : k + SPAN], reference).max() <= RADIUS:
            return k
    return None


def validate(x, y):
    # Rigid changes of coordinate system cannot disguise reused frame content.
    for z in (x, y):
        i, j = np.triu_indices(len(z), k=1)
        if (rmsd(z[i], z[j]) < 1e-8).any():
            return "duplicate_frame"
    if (rmsd(x[:, None], y[None, :]) < 1e-8).any():
        return "copied_across_runs"
    return None


def verdict(x, y, dx, dy, threshold):
    far = dx >= threshold
    i = window(x, far)
    if i is None:
        return ("brief_or_dispersed" if far.any() else "near_A"), None, None, None
    # Keep the first anchor fixed, then inspect the second trajectory.
    j = window(y, dy >= threshold, x[i])
    best_radius = min(
        (
            rmsd(y[k : k + SPAN], x[i]).max()
            for k in range(len(y) - SPAN + 1)
            if (dy[k : k + SPAN] >= threshold).all()
        ),
        default=None,
    )
    state = "reproduced" if j is not None else "not_reproduced"
    return state, i, j, best_radius


def controls(a):
    """Test-only shapes. No synthetic deformation is a physical positive."""
    # Rotate just the first/last three sites around the neighbouring C-alpha.
    # Keep every adjacent distance and leave the interior untouched.
    ends = np.broadcast_to(a, (2, SPAN, *a.shape)).copy()
    for view in (ends, ends[:, :, ::-1]):
        delta = view[0, 0, :3] - view[0, 0, 3]
        axis = np.cross(delta[0], delta[1])
        axis /= np.linalg.norm(axis)
        t = np.linspace(2.8, 3.2, 2 * SPAN).reshape(2, SPAN, 1, 1)
        view[:, :, :3] = (
            view[:, :, 3:4]
            + delta * np.cos(t)
            + np.cross(axis, delta) * np.sin(t)
            + np.outer(delta @ axis, axis) * (1 - np.cos(t))
        )
    bond = np.linalg.norm(np.diff(ends, axis=-2), axis=-1)
    if not np.allclose(bond, np.linalg.norm(np.diff(a, axis=0), axis=-1)):
        raise ValueError("Terminal rotations broke chain continuity")
    # Give the two runs independent negligible internal jitter so rejection
    # cannot rely on duplicated core coordinates.
    rng = np.random.default_rng(1729)
    ends += rng.normal(0.0, 1e-5, ends.shape)
    # An algebraic dilation checks that a legitimate geometric match can pass.
    direction = a - a.mean(0)
    direction /= np.sqrt((direction[3:-3] ** 2).sum(-1).mean())
    fixture = a + 0.23 * direction + rng.normal(0.0, 0.001, ends.shape)
    repeated = np.repeat(fixture[:, :1], SPAN, axis=1)
    for label, pair, expected in [
        ("terminal", ends, "near_A"),
        ("repeated", repeated, "duplicate_frame"),
        ("copied", fixture[[0, 0]], "copied_across_runs"),
        ("geometric_positive", fixture, "reproduced"),
    ]:
        x, y = pair[..., 3:-3, :]
        dx, dy = rmsd(pair[..., 3:-3, :], a[3:-3])
        result = validate(x, y) or verdict(x, y, dx, dy, FAR)[0]
        if result != expected:
            raise RuntimeError(f"{label}: expected {expected}, got {result}")
        yield dict(
            control=label,
            min_whole_nm=rmsd(pair, a).min(),
            max_core_nm=rmsd(pair[..., 3:-3, :], a[3:-3]).max(),
            naive_both_far=int((rmsd(pair, a) >= FAR).all()),
            result=result,
        )


def read_ledger():
    with LEDGER.open() as stream:
        rows = list(csv.DictReader(stream))
    lookup = {(r["domain"], r["op"]): r for r in rows}
    if len(rows) != len(lookup) or len(rows) != 15:
        raise ValueError("Incomplete domain ledger")
    jobs = {}
    inputs = [SOURCE, LEDGER, Path(__file__).resolve()]
    for domain in sorted({r["domain"] for r in rows}):
        prep, x, y = (lookup[domain, op] for op in ("prep", "ref1", "ref2"))
        if int(x["steps"]) != 5000 or int(y["steps"]) != 5000:
            raise ValueError("Unexpected control length")
        jobs[domain] = (
            50,
            0.2,
            float(prep["process_s"]),
            [(int(r["seed"]), float(r["process_s"])) for r in (x, y)],
        )
    stock = []
    for seed in (101, 202):
        path = STOCK / f"ns_stock_{seed}.log"
        inputs.append(path)
        stock.append((seed, float(re.search(r"([0-9.]+) real\b", path.read_text())[1])))
    jobs["villin"] = (20, 50.0, None, stock)
    return jobs, {
        os.path.relpath(p, HERE): hashlib.sha256(p.read_bytes()).hexdigest() for p in inputs
    }


def write(path, rows):
    with path.open("x", newline="") as f:
        out = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        out.writeheader()
        for row in rows:
            out.writerow(
                {
                    k: f"{v:.8f}" if isinstance(v, (float, np.floating)) else v
                    for k, v in row.items()
                }
            )


def replay(out):
    start, cpu = time.perf_counter(), time.process_time()
    out.mkdir(parents=True, exist_ok=False)
    jobs, hashes = read_ledger()
    runs, paired, tests, times = [], [], [], []
    with np.load(SOURCE, allow_pickle=False) as data:
        if {k[:-5] for k in data.files if k.endswith("_refs")} != jobs.keys():
            raise ValueError("Reference domains differ from source ledger")
        for name, (n, dt, prep_s, meta) in jobs.items():
            mark = time.perf_counter()
            a = data[name + "_initial"].astype(float)
            z = data[name + "_refs"].astype(float)
            if z.shape != (2, n, *a.shape) or meta[0][0] == meta[1][0]:
                raise ValueError("Need two distinct velocity seeds with compatible shapes")
            if not np.isfinite(z).all() or not np.isfinite(a).all():
                raise ValueError("Missing coordinates")
            bonds = np.linalg.norm(np.diff(np.vstack((a[None], *z)), axis=-2), axis=-1)
            if bonds.min() < 0.25 or bonds.max() > 0.45:
                raise ValueError("Check nm units and chain continuity")
            if rmsd(a[:, (1, 2, 0)] + 1, a) >= 1e-8 or rmsd(a[:, (1, 0, 2)], a) <= 1e-8:
                raise ValueError("Kabsch alignment failed rotation or mirror check")
            tests.extend(dict(domain=name, **test) for test in controls(a))
            for coords in (z[:, :, 3:-3], z):
                failure = validate(*coords)
                if failure:
                    raise ValueError(f"{name}: {failure}")
            for k, (seed, elapsed) in enumerate(meta):
                x, y = z[k], z[1 - k]
                core = rmsd(x[:, 3:-3], a[3:-3])
                whole = rmsd(x, a)
                runs.append(
                    dict(
                        domain=name,
                        seed=seed,
                        frames=n,
                        stride_ps=dt,
                        horizon_ps=n * dt,
                        whole_max_nm=whole.max(),
                        core_max_nm=core.max(),
                        whole_far_frames=(whole >= FAR).sum(),
                        core_far_frames=(core >= FAR).sum(),
                        process_s=elapsed,
                        shared_prep_once_s=prep_s if not k else None,
                    )
                )
                for trim, limit in [(3, 0.10), (3, 0.12), (3, FAR), (3, 0.18), (0, FAR)]:
                    idx = slice(trim, -trim if trim else None)
                    u, v = x[:, idx], y[:, idx]
                    dx = core if trim else whole
                    dy = rmsd(v, a[idx])
                    state, i, j, best = verdict(u, v, dx, dy, limit)
                    paired.append(
                        dict(
                            domain=name,
                            first_seed=seed,
                            second_seed=meta[1 - k][0],
                            trim=trim,
                            far_nm=limit,
                            radius_nm=RADIUS,
                            span=SPAN,
                            anchor_ps=None if i is None else (i + 1) * dt,
                            second_end_ps=None if j is None else (j + SPAN) * dt,
                            best_second_radius_nm=best,
                            horizon_per_run_ps=n * dt,
                            censored=int(j is None),
                            outcome=state,
                        )
                    )
            times.append(dict(domain=name, replay_wall_s=time.perf_counter() - mark))
    write(out / "runs.csv", runs)
    write(out / "paired.csv", paired)
    write(out / "controls.csv", tests)
    write(out / "costs.csv", times)
    manifest = dict(
        inputs_sha256=hashes,
        python=platform.python_version(),
        numpy=np.__version__,
        host=platform.machine(),
        replay_wall_s=time.perf_counter() - start,
        replay_cpu_s=time.process_time() - cpu,
        output_sha256={
            p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(out.glob("*.csv"))
        },
    )
    (out / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")


def verify():
    with tempfile.TemporaryDirectory() as temp:
        rebuilt = Path(temp) / "regression"
        replay(rebuilt)
        for name in ("runs.csv", "paired.csv", "controls.csv"):
            if (rebuilt / name).read_bytes() != (ARCHIVE / name).read_bytes():
                raise ValueError(f"Mismatch in {name}")

        def manifest(path):
            return json.loads((path / "manifest.json").read_text())

        if manifest(rebuilt)["inputs_sha256"] != manifest(ARCHIVE)["inputs_sha256"]:
            raise ValueError("Archive source changed")
        for p in ("runs.csv", "paired.csv", "controls.csv", "costs.csv"):
            if (
                hashlib.sha256((ARCHIVE / p).read_bytes()).hexdigest()
                != manifest(ARCHIVE)["output_sha256"][p]
            ):
                raise ValueError(f"Result hash mismatch in {p}")
        with (ARCHIVE / "costs.csv").open() as stream:
            rows = list(csv.DictReader(stream))
        if [r["domain"] for r in rows] != list(read_ledger()[0]) or not all(
            0 < float(r["replay_wall_s"]) <= manifest(ARCHIVE)["replay_wall_s"] for r in rows
        ):
            raise ValueError("Invalid replay costs")
        print("B3 regression replay and SHA-256 checks passed.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, help="Optional new output directory")
    args = parser.parse_args()
    if args.out:
        replay(args.out)
    else:
        verify()
