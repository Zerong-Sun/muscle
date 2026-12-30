"""Static A-only smoke test. Never imports scores, trajectories or an integrator."""

import csv
import hashlib
import json
import sys
import tempfile
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
V1 = HERE.parents[1] / "v1"
sys.path.insert(0, str(V1))
import generator  # noqa: E402
import policy  # noqa: E402
from model import Geometry, rms  # noqa: E402


def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def build(g, seed):
    return generator.proposals(g, np.random.default_rng([seed, 0]))


def compare(path):
    a = np.load(path, allow_pickle=False)
    original = a.copy()
    g = Geometry(a)
    for seed in (31901, 31902):
        for label, fn in (("v1", policy.proposals), ("block", generator.proposals)):
            start = time.process_time()
            pool = fn(g, np.random.default_rng([seed, 0]))
            cpu = time.process_time() - start
            assert pool.shape == (64, *a.shape) and np.isfinite(pool).all()
            np.testing.assert_array_equal(a, original)
            sel, stats = policy.select(g, pool)
            ids = np.array([k for k in sel if k >= 0], int)
            ok, retained, changed, r = stats.T
            accepted = (ok > 0) & (retained >= 0.7) & (r <= 0.60)
            goal = accepted & (r >= 0.16) & (r <= 0.25) & (changed >= 3)
            closest = min(rms(pool[k + 1 :], pool[k]).min() for k in range(63))
            if label == "block":
                assert closest > 1e-6
                if seed == 31901:
                    np.testing.assert_array_equal(pool, build(g, seed))
                    # A rigid rotation/translation of the input must carry through to the output.
                    moved = Geometry(a[:, (1, 2, 0)] + 1.5)
                    np.testing.assert_allclose(
                        pool[:, :, (1, 2, 0)] + 1.5, build(moved, seed), rtol=0, atol=1e-8
                    )
            yield dict(
                case=path.stem,
                seed=seed,
                method=label,
                n=len(a),
                raw=len(pool),
                accepted=int(accepted.sum()),
                in_band=int(goal.sum()),
                selected=len(ids),
                selected_in_band=int(goal[ids].sum()),
                closest_nm=f"{closest:.7f}",
                median_nm=f"{np.median(r):.7f}",
                median_changes=f"{np.median(changed):.1f}",
                generation_cpu_s=cpu,
            )


def main():
    assert digest(HERE / "generator.py") == (HERE / "LOCK.sha256").read_text().split()[0]
    inputs = sorted(
        f
        for tag in ("panel", "replication", "midrange")
        for f in (V1 / tag / "public").glob("*.npy")
    )
    assert len(inputs) == 12
    source = {
        str(p.relative_to(V1)): digest(p) for p in inputs + [V1 / "model.py", V1 / "policy.py"]
    }
    values = [r for p in inputs for r in compare(p)]
    metrics = {
        r["case"] + "_" + str(r["seed"]) + "_" + r["method"]: r.pop("generation_cpu_s")
        for r in values
    }
    with tempfile.TemporaryDirectory(dir=HERE) as tmp:
        p = Path(tmp) / "development.csv"
        with p.open("w") as stream:
            writer = csv.DictWriter(stream, fieldnames=list(values[0]), lineterminator="\n")
            writer.writeheader()
            writer.writerows(values)
        if "--archive" in sys.argv:
            out = HERE / "results/2026-12-29/dev01"
            out.mkdir(parents=True, exist_ok=False)
            (out / "development.csv").write_bytes(p.read_bytes())
            (out / "inputs.json").write_text(
                json.dumps(
                    dict(
                        sha256=source,
                        python=sys.version,
                        numpy=np.__version__,
                        generation_cpu_s=metrics,
                    ),
                    indent=2,
                )
                + "\n"
            )
        else:
            out = HERE / "results/2026-12-29/dev01"
            assert p.read_bytes() == (out / "development.csv").read_bytes()
            assert source == json.loads((out / "inputs.json").read_bytes())["sha256"]
    for name in ("v1", "block"):
        subset = [r for r in values if r["method"] == name]
        print(
            name,
            {
                k: sum(r[k] for r in subset)
                for k in ("raw", "accepted", "in_band", "selected", "selected_in_band")
            },
            min(float(r["closest_nm"]) for r in subset),
            sum(t for k, t in metrics.items() if k.endswith(name)),
        )


if __name__ == "__main__":
    main()
