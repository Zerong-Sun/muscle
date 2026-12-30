"""Two-replica contact model and fresh V8-compatible CPU workers."""

import hashlib
import os
import subprocess
import sys
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path
from time import perf_counter

import numpy as np

HERE = Path(__file__).resolve().parent
V8 = HERE.parent / "v8"
OUT = HERE / "results/1gcyA02"
ROOT = 2026123111
SCALES = (0.4, 0.75, 1.0, 1.25)


def local(name):
    spec = spec_from_file_location("v11_" + name, V8 / (name + ".py"))
    mod = module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


v = local("trial")
v.ROOT = ROOT
v.TARGETS = SCALES
REF = v.INTERNAL / "data/1gcyA02.npz"


def states(x):
    pairs = v.PAIRS
    d = np.linalg.norm(x[..., pairs[:, 0], :] - x[..., pairs[:, 1], :], axis=-1)
    return (d >= 0.83).all(-1).astype(int) - (d < 0.77).all(-1).astype(int)


def contacts():
    i, j = np.triu_indices(56, 4)
    keep = ~np.isin(i, v.PAIRS.ravel()) & ~np.isin(j, v.PAIRS.ravel())
    return np.stack((i[keep], j[keep]), axis=-1)


def fit(dev):
    assert dev.shape == (2, 400, 56, 3)
    with np.load(v.A) as f:
        a = f["x0"][f["ca"]]
    pairs = np.vstack((v.PAIRS, contacts()))
    flags = states(dev)
    i, j = pairs.T
    d = np.linalg.norm(dev[:, :, i] - dev[:, :, j], axis=-1)
    opened = [r[s == 1] for r, s in zip(d, flags, strict=True)]
    closed = [r[s == -1] for r, s in zip(d, flags, strict=True)]
    diff = np.stack(
        [(u < 0.8).mean(0) - (c < 0.8).mean(0) for u, c in zip(opened, closed, strict=True)]
    )
    strength = np.abs(diff).min(0)
    idx = np.flatnonzero((np.arange(len(i)) < 3) | ((diff[0] * diff[1] > 0) & (strength > 0.3)))
    goals = np.mean([u.mean(0) for u in opened], axis=0)
    start = np.linalg.norm(a[i] - a[j], axis=1)
    return [
        dict(
            i=int(i[n]),
            j=int(j[n]),
            k=float(8000 if n < 3 else 10000 * strength[n]),
            start=float(start[n]),
            goal=float(np.clip(goals[n], *((1.05, 1.35) if n < 3 else (0.60, 1.25)))),
            contrasts=diff[:, n].tolist(),
        )
        for n in idx
    ]


def checks():
    if not __debug__:
        raise ValueError("enable assertions")
    assert v.digest(HERE / "PROTOCOL.md") == (HERE / "protocol.sha256").read_text().split()[0]
    return dict(
        v8=v.source(),
        trial=v.digest(HERE / "collective.py"),
        protocol=v.digest(HERE / "PROTOCOL.md"),
    )


def worker(folder, b, arm):
    checks()
    if arm == "generate":
        edges = v.read(folder / "edges.json")
        create = v.make_system

        def guided(mm, app, top, ca):
            xml, raw, _ = create(mm, app, top, ca)
            steer = mm.XmlSerializer.clone(raw)
            f = mm.CustomBondForce("0.5*k*(r-a-target*(b-a))^2")
            f.addGlobalParameter("target", SCALES[0])
            for name in ("k", "a", "b"):
                f.addPerBondParameter(name)
            for e in edges:
                f.addBond(int(ca[e["i"]]), int(ca[e["j"]]), [e["k"], e["start"], e["goal"]])
            steer.addForce(f)
            return xml, raw, steer

        v.make_system = guided
    v.execute(folder, b, arm)


def launch(folder):
    start = perf_counter()
    folder.mkdir(parents=True, exist_ok=False)
    freeze = folder / "freeze.json"
    v.save(freeze, dict(source=checks(), seed=ROOT, order=v.ORDER, python=sys.version))
    tick = perf_counter()
    with np.load(REF) as data:
        dev = data["refs"][:2].copy()
    v.save(folder / "edges.json", fit(dev))
    v.save(
        folder / "development.json",
        dict(
            dev_sha=hashlib.sha256(dev.tobytes()).hexdigest(),
            replicas=[0, 1],
            edges=v.digest(folder / "edges.json"),
        ),
    )
    train = perf_counter() - tick
    ledger = []
    env = dict(
        os.environ,
        OPENMM_CPU_THREADS="2",
        VECLIB_MAXIMUM_THREADS="1",
        OPENBLAS_NUM_THREADS="1",
        OMP_NUM_THREADS="1",
        PYTHONDONTWRITEBYTECODE="1",
    )
    for b, arm in v.ORDER:
        tick = perf_counter()
        subprocess.run(
            [sys.executable, "-B", __file__, str(folder), str(b), arm], env=env, check=True
        )
        seconds = perf_counter() - tick
        print(arm, b, seconds, flush=True)
        ledger.append(
            dict(arm=arm, block=b, seconds=seconds, sha=v.digest(folder / f"{arm}-{b}.json"))
        )
    v.save(
        folder / "wall.json",
        dict(
            ledger=ledger,
            freeze=v.digest(freeze),
            development=v.digest(folder / "development.json"),
            training_s=train,
            elapsed_s=perf_counter() - start,
        ),
    )


if __name__ == "__main__":
    if len(sys.argv) == 4:
        worker(Path(sys.argv[1]), int(sys.argv[2]), sys.argv[3])
    else:
        launch(OUT if len(sys.argv) == 1 else Path(sys.argv[1]))
