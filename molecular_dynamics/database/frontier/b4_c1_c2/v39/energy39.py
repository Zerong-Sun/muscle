"""Evaluate the raw OpenMM energy only after nonlinear proposals have been frozen."""

import hashlib
import json
import sys
from pathlib import Path
from time import perf_counter as now

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "v37"))
import transport37 as tr  # noqa: E402


def score(name, root):
    import worker31 as w

    t = now()
    src = HERE.parent / "v38/results" / name
    digest = json.loads((src / "ledger.json").read_text())["system"]
    _, ca, pairs = tr.f.geometry(name)
    raw = w.system(name, pairs + 1, ca)
    mm = w.mm
    assert digest == hashlib.sha256(mm.XmlSerializer.serialize(raw).encode()).hexdigest()
    ctx = mm.Context(raw, mm.VerletIntegrator(0.001), w.PLATFORM, dict(w.PROPS, Threads="1"))
    folder = root / name
    energy = []
    with np.load(folder / "proposal.npz") as z:
        for y in z["y"]:
            ctx.setPositions(y)
            energy.append(ctx.getState(energy=True).getPotentialEnergy()._value)
    assert np.isfinite(energy).all()
    info = dict(e1=energy, system=digest, energy_s=now() - t)
    with (folder / "energy.json").open("x") as fh:
        json.dump(info, fh, indent=2)
        fh.write("\n")


if __name__ == "__main__":
    for d in tr.f.DOMAINS:
        score(d, Path(sys.argv[1]))
