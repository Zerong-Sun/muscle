"""Independent V35 correction. The V31 closed-arm IDs retain their paired MD seeds."""

import hashlib
import sys
from pathlib import Path
from time import perf_counter

import numpy as np

HERE = Path(__file__).resolve().parent
V31 = HERE.parents[1] / "v31"
D = "1ha8A00"
PREV = V31 / "results" / D
POOL = HERE.parent / "results" / D
sys.path.insert(0, str(V31))
import run31 as r  # noqa: E402


def lock():
    for p in (HERE / "protocol.sha256", V31 / "protocol.sha256", V31 / "score.sha256"):
        for line in p.read_text().splitlines():
            sha, name = line.split()
            assert r.digest(p.parent / name) == sha
    meta = r.read(POOL / "pool.json")
    assert r.digest(POOL / "pool.npz") == meta["sha256"]
    with np.load(POOL / "pool.npz") as z, np.load(r.source(D)) as f:
        np.testing.assert_array_equal(z["ids"], np.arange(4))
        np.testing.assert_array_equal(z["target"], -np.ones(4))
        np.testing.assert_array_equal(z["ca"], f["ca"])
        assert np.flatnonzero(z["valid"]).tolist() == meta["selected"]
    return dict(
        valid=meta["selected"],
        v31_ids=[i + 4 for i in meta["selected"]],
        pool=meta["sha256"],
        metadata=r.digest(POOL / "pool.json"),
        protocol=r.digest(HERE / "protocol.sha256"),
        reference={
            n: r.digest(PREV / n)
            for n in ("plan.json", "direct.npz", "direct.json", "minimized.npz", "minimized.json")
        },
    )


def run(out):
    import worker31 as w

    plan = lock()
    if not plan["valid"]:
        raise ValueError("no preview-eligible candidates")
    out.mkdir(exist_ok=False, parents=True)
    r.save(out / "plan.json", plan)
    with np.load(POOL / "pool.npz") as z, np.load(PREV / "minimized.npz") as old:
        xs = z["starts"]
        ca = z["ca"]
        a = old["reference"]
    pairs = r.read(r.task(D))["pairs"]
    raw = w.system(D, pairs, ca)
    sha = hashlib.sha256(w.mm.XmlSerializer.serialize(raw).encode()).hexdigest()
    assert sha == r.read(PREV / "minimized.json")["system_sha256"]
    header = dict(
        openmm=w.mm.__version__,
        props=w.PROPS,
        system_sha256=sha,
        plan=r.digest(out / "plan.json"),
        numpy=np.__version__,
    )
    ctx = w.mm.Context(raw, w.mm.VerletIntegrator(0.002), w.PLATFORM, w.PROPS)
    rows = []
    starts = []
    for slot in plan["valid"]:
        t = perf_counter()
        ctx.setPositions(xs[slot])
        ctx.applyConstraints(1e-6)
        before = ctx.getState(energy=True).getPotentialEnergy()._value
        w.mm.LocalEnergyMinimizer.minimize(ctx, 10.0, 100)
        s = ctx.getState(energy=True, positions=True)
        y = s.getPositions(asNumpy=True)._value
        after = s.getPotentialEnergy()._value
        if not np.isfinite(y).all() or not np.isfinite([before, after]).all():
            raise ValueError("nonfinite correction")
        starts.append(y)
        rows.append(
            dict(
                slot=slot,
                id=slot + 4,
                before_kj_mol=before,
                after_kj_mol=after,
                elapsed_s=perf_counter() - t,
            )
        )
    del ctx
    np.savez_compressed(
        out / "minimized.npz",
        starts=starts,
        reference=a,
        ca=ca,
        ids=plan["v31_ids"],
        target=-np.ones(len(rows), int),
    )
    r.save(
        out / "minimized.json", dict(**header, records=rows, sha256=r.digest(out / "minimized.npz"))
    )
    w.propagate(out, D, "deep", ca, raw, header)


if __name__ == "__main__":
    run(Path(sys.argv[1]).resolve())
