"""CPU Reference on the actual GPU readback. Run only during N02 packing."""

from hashlib import sha256
import json
from pathlib import Path
from time import perf_counter

from prepare import mm, np, topology, GRIDS


def reference(src, path):
    out = {}
    jobs = json.loads((src / "plan.json").read_text())["jobs"]
    for slot, job in enumerate(jobs):
        if job["arm"] != "base" or job["kind"] != "timed":
            continue
        t = perf_counter()
        case, seed = job["case"], job["seed"]
        dest = src / f"{slot:03d}"
        meta = json.loads((dest / "meta.json").read_text())
        x = np.load(dest / "x.npy", allow_pickle=False)[0].astype("<f8")
        assert mm.__version__ == meta["openmm"] and mm.version.git_revision == meta["revision"]
        system, _, nb = topology(case)
        assert sha256(mm.XmlSerializer.serialize(system).encode()).hexdigest() == meta["system"]
        nb.setPMEParameters(3.12341327434, *(2 * g for g in GRIDS[case]))
        ctx = mm.Context(
            system, mm.VerletIntegrator(0.002), mm.Platform.getPlatformByName("Reference")
        )
        ctx.setPositions(x)
        st = ctx.getState(positions=True, energy=True, forces=True)
        assert np.array_equal(st.getPositions(asNumpy=True)._value, x)
        tag = f"{case}_{seed}_"
        out[tag + "x"] = x
        out[tag + "u"] = st.getPotentialEnergy()._value
        out[tag + "f"] = st.getForces(asNumpy=True)._value
        del ctx
        out[tag + "wall_s"] = perf_counter() - t
    with (path / "reference.npz").open("xb") as f:
        np.savez_compressed(f, **out)
