"""Rebuild development features and independently project every archived GPU frame."""

import argparse
import os
import sys
from pathlib import Path
from time import perf_counter

START = perf_counter()
# Include heavy library imports in the measured scoring stage.
import common as c  # noqa: E402
import evaluate as e  # noqa: E402
import features as f  # noqa: E402
import h5py  # noqa: E402
import mdtraj as md  # noqa: E402
import numpy as np  # noqa: E402


def features(raw, top):
    area = f.exposure(md.Trajectory(raw / 10, top))
    g, _ = f.geometry(raw, top, area)
    scaled = np.rint(g * f.scales())
    assert np.isfinite(scaled).all() and np.abs(scaled).max() < 32767
    return scaled.astype("i2")


def score(out, dest):
    dest.mkdir(parents=True, exist_ok=False)
    h5 = Path(os.environ["H5"])
    assert c.digest(h5) == c.SHA
    xyz, _, logs = e.verify_md(out)
    with np.load(out / "bridges.npz") as z:
        raw = z["raw"]
        ids = np.unique(z["pairs"])
    with h5py.File(h5) as h:
        group = h[c.CODE]
        top = f.topology(group)
        assert [(atom.name, atom.element.symbol) for atom in top.atoms] == [
            (line[12:16].strip(), line[76:78].strip()) for line in c.lines
        ]
        dev = np.stack([group[f"320/{r}/coords"][:400] for r in (0, 1)])
        t0 = perf_counter()
        g = np.stack([features(x, top) for x in dev])
        np.testing.assert_array_equal(np.load(c.INPUT)["geometry"][0, :2], g)
        t1 = perf_counter()
        fitted = e.projection()
        t2 = perf_counter()
        assert fitted.shape == (5, 400)
        ca = np.stack([group[f"320/{r}/coords"][:400][:, c.ca] for r in range(5)]) / 10
    atoms = np.concatenate((raw.reshape(-1, 799, 3), xyz.reshape(-1, 799, 3)))
    encoded = features(atoms * 10, top)
    np.savez_compressed(
        dest / "reference.npz",
        geometry=encoded,
        ca_nm=ca,
        ids=ids,
        selected_nm=dev.reshape(-1, 799, 3)[ids] / 10,
    )
    rows = e.analyze(out, dest / "reference.npz", dest)
    times = c.read(out / "wall.json")["times"]
    for item, nodes in [("direct", [0]), ("interior", [1, 2, 3]), ("target", [4])]:
        times[item] = {
            k: sum(r[k] for r in logs if r["node"] in nodes)
            for k in ("compute_s", "setup_s", "min_s", "md_s")
        }
    ledger = c.read(out / "md.json")["ledger"]
    times["archive_s"] = sum(p["archive_s"] for p in ledger)
    times["rebuild_training_features_s"] = t1 - t0
    times["refit_and_verify_s"] = t2 - t1
    times["audit_s"] = perf_counter() - START
    times["end_to_end_s"] = times["total"] + times["audit_s"]
    files = {p.name: c.digest(p) for p in dest.iterdir()}
    scripts = {
        p.name: c.digest(p)
        for p in [
            Path(__file__),
            c.HERE / "evaluate.py",
            c.B / "features.py",
            c.B / "modes.py",
            c.B / "visits.py",
        ]
    }
    result = dict(
        times=times,
        files=files,
        scripts=scripts,
        mdtraj=md.__version__,
        numpy=np.__version__,
        python=sys.version,
        h5py=h5py.__version__,
        speed=None,
        kinetic_validity=False,
        equilibrium_validity=False,
    )
    c.dump(dest / "decision.json", result)
    print(times)
    print("Accepted", sum(int(row["pair_ok"]) for row in rows))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("out", type=Path)
    parser.add_argument("dest", type=Path)
    args = parser.parse_args()
    score(args.out, args.dest)
