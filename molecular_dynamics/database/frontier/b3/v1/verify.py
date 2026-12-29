"""Offline checks of the frozen B3 run. --full also repeats dynamics in scratch."""

import argparse
import json
import subprocess
import tempfile
from pathlib import Path

import numpy as np
from collect import PANELS, ROOT, aggregate
from diagnostic import analyze
from evaluate import score
from followup import extend
from frontier import export
from model import Geometry, align, load_kernel, propagate, rms
from readback import decode, read, verify
from search import CXX, HERE, digest


def kernel_test(lib, a):
    rng = np.random.default_rng(19)
    x = a + rng.normal(size=a.shape) * 0.01
    x[-1] = a[0] + np.array([0.25, 0.03, 0.1])  # Include a nonlocal repulsion.
    f = np.empty_like(x)
    work = np.empty_like(x)
    lib.potential(len(a), a, x, f)
    np.testing.assert_allclose(f.sum(axis=0), 0, atol=1e-8)
    for _ in range(6):
        d = rng.normal(size=a.shape)
        d /= np.linalg.norm(d)
        ep = lib.potential(len(a), a, x + 1e-6 * d, work)
        em = lib.potential(len(a), a, x - 1e-6 * d, work)
        np.testing.assert_allclose((em - ep) / 2e-6, (d * f).sum(), rtol=2e-6, atol=1e-4)
    noise = rng.normal(size=(320, *a.shape))
    v = rng.normal(size=a.shape)
    trace, vel = propagate(lib, a, a, v, noise)
    p, pv = propagate(lib, a, a, v, noise[:160])
    q, qv = propagate(lib, a, p[-1], pv, noise[160:])
    np.testing.assert_array_equal(trace, np.concatenate([p, q]))
    np.testing.assert_array_equal(vel, qv)
    rot = np.array([[0.0, -1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]])
    np.testing.assert_allclose(align(a @ rot + 3, a), a, atol=1e-11)
    assert rms(-a, a) > 0.01
    tail = np.repeat(a[None], 3, axis=0)
    g = Geometry(a)
    assert g.gate(tail, a) == "repeat"
    tail[:, 5] = tail[:, 6]
    assert g.gate(tail, a) == "geometry"


def same_tables(lhs, rhs):
    files = sorted(p.name for p in lhs.glob("*.csv"))
    assert files and files == sorted(p.name for p in rhs.glob("*.csv"))
    for name in files:
        assert digest(lhs / name) == digest(rhs / name), name


def check(run, panel, full):
    audit = json.loads((run / "scores/audit.json").read_text())
    for name, sha in audit["code"].items():
        assert digest(HERE / name) == sha
    for name, sha in audit["tables"].items():
        assert digest(run / "scores" / name) == sha
    stages = verify(run, panel / "public", audit["receipt"])
    costs = read(run / "costs.csv")
    assert len(stages) == len(costs) == len({c["run"] for c in costs})
    for c in costs:
        records = stages[c["run"]]
        assert int(c["steps"]) == 5120 and sum(int(r["bytes"]) for r in records) == int(c["bytes"])
        assert all(
            float(records[i - 1]["cpu_s"]) < float(records[i]["cpu_s"])
            for i in range(1, len(records))
        )
        assert records[-1]["cpu_s"] == c["cpu_s"] and records[-1]["wall_s"] == c["wall_s"]
    with tempfile.TemporaryDirectory() as td:
        tmp = Path(td)
        libpath = tmp / "kernel.so"
        subprocess.run([*CXX, str(HERE / "propagate.cpp"), "-o", str(libpath)], check=True)
        smallest = min((panel / "public").glob("*.npy"), key=lambda f: f.stat().st_size)
        kernel_test(load_kernel(libpath), np.load(smallest))
        score(run, panel, tmp / "scores", audit["receipt"], audit["seal"])
        same_tables(run / "scores", tmp / "scores")
        analyze(run, panel, tmp / "diagnostic")
        same_tables(run / "diagnostic", tmp / "diagnostic")
        export(run, panel, tmp / "frontier.csv")
        assert digest(tmp / "frontier.csv") == digest(run / "frontier.csv")
        extend(run, panel, tmp / "extended")
        for name in ("challenge.csv", "traces.npz", "empty.txt"):
            if (run / "extended" / name).exists():
                assert digest(tmp / "extended" / name) == digest(run / "extended" / name)
        # No scoring without the original prediction receipt.
        try:
            verify(run, panel / "public", "0" * 64)
        except ValueError:
            pass
        else:
            raise RuntimeError("accepted wrong receipt")
        if full:
            replay = tmp / "replay"
            subprocess.run(["sh", str(HERE / "run.sh"), str(replay), panel.name], check=True)
            assert digest(run / "segments.csv") == digest(replay / "segments.csv")
            fresh = read(replay / "rounds.csv")
            assert [r["sha256"] for r in fresh] == [r["sha256"] for r in read(run / "rounds.csv")]
            print("All archived prediction files reproduced:", len(fresh))
        else:
            # Recreate gate decisions from the saved quantized tail, including
            # validation segments where the center belongs to the parent.
            for case in sorted({c["case"] for c in costs}):
                job = next(c["run"] for c in costs if c["case"] == case and c["arm"] == "direct")
                a, xyz, nodes, *_ = decode(run, panel / "public", stages[job])
                g = Geometry(a)
                for i, n in enumerate(nodes):
                    center = xyz[n["parent"] if n["source"] == "challenge" else i, -1]
                    assert g.gate(xyz[i, -3:], center) == n["gate"]
    print(panel.name, len(costs), "runs OK")


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--full", action="store_true")
    p.add_argument("--run", choices=list(PANELS))
    args = p.parse_args()
    for name, folder in PANELS.items():
        if not args.run or name == args.run:
            check(HERE / "results/2026-12-29" / name, HERE / folder, args.full)

    if not args.run:
        with tempfile.TemporaryDirectory() as tmpdir:
            aggregate(Path(tmpdir) / "combined")
            same_tables(ROOT / "combined", Path(tmpdir) / "combined")
            print("B3 consolidated ledgers OK")
