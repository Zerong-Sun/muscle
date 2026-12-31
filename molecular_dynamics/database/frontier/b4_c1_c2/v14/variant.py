"""V14b. Change only the alpha hydrogen's local frame and its signed-volume term."""

import argparse
import os
import subprocess
import sys
from pathlib import Path
from time import perf_counter
from unittest.mock import patch

import run

HERE = run.HERE
V7 = run.V7


def generate(out):
    import coordinates as c
    import numpy as np

    h_ids = np.array([[g[k] for k in ("N", "CA", "C", "HA")] for g in c.RES if "CB" in g])
    refs = {h: (a, n, b) for n, a, b, h in h_ids}
    remap = [(atom, *refs[atom]) if atom in refs else (atom, p, q, r) for atom, p, q, r in c.ZMAT]
    assert len(h_ids) == 44 and not (c.volume(c.REF, h_ids) * c.HAND >= 0).any()

    class PairedProjection(c.Projection):
        def objective(self, x, seed):
            value, gradient = super().objective(x, seed)
            y = x.reshape(-1, 3)
            grad = gradient.reshape(-1, 3)
            n, a, b, h = h_ids.T
            u, v, w = y[n] - y[a], y[b] - y[a], y[h] - y[a]
            vw = np.cross(v, w)
            residual = np.minimum(-c.HAND * np.sum(u * vw, axis=-1) - 0.0012, 0)
            scale = (-c.HAND * residual * 45**2)[:, None]
            gn, gb, gh = scale * vw, scale * np.cross(w, u), scale * np.cross(u, v)
            grad[n] += gn
            grad[b] += gb
            grad[h] += gh
            grad[a] -= gn + gb + gh
            return value + 0.5 * 45**2 * (residual @ residual), gradient

    with patch.object(c, "ZMAT", remap), patch.object(c, "Projection", PairedProjection):
        run.generate(out)


def execute(out):
    started = perf_counter()
    out.mkdir(exist_ok=False, parents=True)
    for path, checksum in [
        ("PROTOCOL_B.md", "protocol_b.sha256"),
        ("PROTOCOL.md", "protocol.sha256"),
    ]:
        assert run.digest(HERE / path) == (HERE / checksum).read_text().split()[0]
    import json

    first = json.loads((out.parent / "V14/freeze.json").read_text())
    for name, digest in first["lock"].items():
        assert run.digest(HERE / name) == digest
    first["lock"].update(
        {
            name: run.digest(HERE / name)
            for name in ("PROTOCOL_B.md", "protocol_b.sha256", "variant.py")
        }
    )
    run.save(out / "freeze.json", first)
    times = {}
    for name, python, script in [
        ("build", sys.executable, "variant.py"),
        ("gpu", os.environ["P"], "run.py"),
    ]:
        tick = perf_counter()
        subprocess.run([python, "-B", str(HERE / script), str(out), "--stage", name], check=True)
        times[name] = perf_counter() - tick
    times["total"] = perf_counter() - started
    run.save(
        out / "wall.json",
        dict(
            times=times,
            freeze=run.digest(out / "freeze.json"),
            md_hash=run.digest(out / "md.json"),
            proposal=run.digest(out / "proposal.json"),
        ),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("out", type=Path)
    parser.add_argument("--stage", choices=["build"])
    args = parser.parse_args()
    if args.stage:
        generate(args.out)
    else:
        execute(args.out)
