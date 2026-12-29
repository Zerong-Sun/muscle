"""Select paired starting coordinates without peeking beyond first confirmation."""

import csv
import json
import sys
from pathlib import Path

import h5py
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "v1"))
import features as f  # noqa: E402
from experiment import clock, duration  # noqa: E402

MD = HERE.parents[1] / "v1/results/2026-12-29/03-md"


def select(path, out):
    import mdtraj as md

    start = clock()
    p = json.loads((HERE / "plan.json").read_text())
    domain = p["domain"]
    (source,) = (r for r in f.manifest() if r["domain"] == domain)
    f.require(f.checksum(path) == source["sha256"], domain)
    with (MD / "events.csv").open() as file:
        events = list(csv.DictReader(file))
    topo = {}
    cases = {r["case"]: r for r in json.loads((MD / "states.json").read_text())["cases"]}
    xyz = []
    meta = []
    with h5py.File(path) as h, np.load(MD / "projections.npz") as z:
        data = h[domain]
        top = f.topology(data)
        topo["atoms"] = [
            (a.name, a.residue.index, a.residue.name, a.element.symbol) for a in top.atoms
        ]
        for t, temp in enumerate(p["temperatures_K"]):
            name = f"{domain}_{temp}K"
            model = cases[name]["model"]
            for r in p["held"]:
                rid = f"sampling/{domain}/{temp}/{r}"
                for side in [0, 1]:
                    candidates = [
                        e for e in events if e["record_id"] == rid and int(e["state"]) == side
                    ]
                    if not candidates:
                        raise ValueError(f"no source {rid} {side}")
                    frame = int(candidates[0]["confirmed"])
                    q = float(z[name + "_q"][r - 2, frame])
                    f.require(q * (2 * side - 1) >= 0.60, "outside core")
                    raw = data[f"{temp}/{r}/coords"][frame : frame + 1]
                    area = f.exposure(md.Trajectory(raw / 10, top))
                    a, _ = f.geometry(raw, top, area)
                    q_rebuilt = float(
                        (np.rint(a[0] * f.scales()) / f.scales()) @ model["weight"]
                        + model["offset"]
                    )
                    f.require(
                        q_rebuilt * (2 * side - 1) >= 0.60, "start lost in SASA recomputation"
                    )
                    xyz.append(raw[0])
                    meta.append(
                        dict(
                            index=len(meta),
                            source=rid,
                            temp=temp,
                            replica=r,
                            side=side,
                            frame=frame,
                            original_q=q,
                            recomputed_q=q_rebuilt,
                            seed=p["seed_base"] + 1000 * t + 100 * r + 10 * side,
                        )
                    )
    out.mkdir(parents=True, exist_ok=True)
    file = out / "starts.npz"
    f.require(not file.exists(), "overwrite")
    np.savez_compressed(file, xyz_angstrom=np.array(xyz))
    report = dict(
        cases=meta,
        **topo,
        source=source,
        sha256=f.checksum(file),
        freeze=f.checksum(MD / "freeze.json"),
        plan=f.checksum(HERE / "plan.json"),
        **duration(start),
    )
    (out / "starts.json").write_text(json.dumps(report, separators=(",", ":")) + "\n")
    print(
        "selected",
        len(meta),
        "starts; max |Δq|",
        max(abs(r["original_q"] - r["recomputed_q"]) for r in meta),
    )


if __name__ == "__main__":
    select(Path(sys.argv[1]), Path(sys.argv[2]))
