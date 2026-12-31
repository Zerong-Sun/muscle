"""Paired offline proposal on each of the saved V37 starts. No additional MD."""

import csv
import hashlib
import json
import sys
from pathlib import Path
from time import perf_counter as now

import frame38 as m
import numpy as np


def launch(name, outdir):
    import worker31 as w

    t = now()
    out = outdir / name
    out.mkdir(parents=True, exist_ok=False)
    f = m.tr.f
    src = m.HERE.parent / "v37/results" / name
    info = json.loads((src / "ledger.json").read_text())
    with np.load(src / "shots.npz") as z:
        data = {k: z[k] for k in z.files if k != "y"}
    with np.load(m.HERE.parent / "v33/results" / name / "bank.npz") as z:
        bonds = z["bonds"]
    with (src / "shots.csv").open() as fh:
        records = list(csv.DictReader(fh))
    _, ca, pairs = f.geometry(name)
    raw = w.system(name, pairs + 1, ca)
    mm = w.mm
    assert hashlib.sha256(mm.XmlSerializer.serialize(raw).encode()).hexdigest() == info["system"]
    ctx = mm.Context(raw, mm.VerletIntegrator(0.001), w.PLATFORM, dict(w.PROPS, Threads="1"))

    def energy(x):
        ctx.setPositions(x)
        return ctx.getState(energy=True).getPotentialEnergy()._value

    init = now()
    op = m.Local(data["anchors"], data["p"], data["h"], data["mass"], bonds)
    info.update(fit_s=now() - init, smallest_singular=float(op.sigma.min()), setup_s=now() - t)
    ys = []
    for row, x in zip(records, data["x"], strict=True):
        mark = now()
        s = int(row["s"])
        y = op.apply(x, s) if s else x
        end = int(f.label(f.distances(y[ca], pairs)))
        err = float(abs(op.apply(y, -s) - x).max()) if s else 0.0
        e0, e1 = energy(x), energy(y)
        assert abs(e0 - float(row["e0"])) < 1.0e-6 and err < 1.0e-9
        metric = op.metric(y) - op.metric(x)
        ratio = (e0 - e1) / f.RT + metric
        assert np.isfinite([e0, e1, metric, ratio]).all()
        take = int(s * end == -1 and np.log(float(row["u"])) < ratio)
        ys.append(y)
        row.update(
            end=end,
            e0=e0,
            e1=e1,
            metric=metric,
            ratio=ratio,
            back=err,
            accept=take,
            md_s=0.0,
            move_s=now() - mark,
        )
    np.savez_compressed(out / "shots.npz", **data, y=ys)
    with (out / "shots.csv").open("x") as fh:
        wr = csv.DictWriter(fh, records[0], lineterminator="\n")
        wr.writeheader()
        wr.writerows(records)
    info.update(total_s=now() - t)
    (out / "ledger.json").write_text(json.dumps(info, indent=2) + "\n")
    print(info, flush=True)


if __name__ == "__main__":
    for d in m.tr.f.DOMAINS:
        launch(d, Path(sys.argv[1]))
