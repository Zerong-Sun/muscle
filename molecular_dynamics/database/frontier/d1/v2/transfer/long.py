"""Evaluator only. A systematic 1-in-10 sample from the first 400 archived saves."""

from pathlib import Path
import sys
import json
from time import perf_counter, process_time
import numpy as np
import h5py
from .extract import HERE
from ...v1.panel import sha, read, table, check


def extract(out, cache, dest):
    for mode in ("sequence", "start"):
        check(out / mode, json.loads((out / mode / "freeze.json").read_text())["files"])
    arrays, ledger = {}, []
    dest.mkdir()
    for r in read(HERE / "external.csv"):
        t, c = perf_counter(), process_time()
        d = r["domain"]
        path = cache / (d + ".h5")
        if sha(path) != r["sha256"]:
            raise ValueError(d)
        with h5py.File(path) as f:
            h = f[d]
            pdb = h["pdbProteinAtoms"][()].decode()
            if pdb != (out / "data" / (d + ".pdb")).read_text():
                raise ValueError("atom order")
            lines = [s for s in pdb.splitlines() if s.startswith(("ATOM", "HETATM"))]
            ca = [i for i, s in enumerate(lines) if s[12:16].strip() == "CA"]
            arrays[d + "_initial"] = np.array(
                [[float(lines[i][j : j + 8]) / 10 for j in (30, 38, 46)] for i in ca]
            )
            for temp in (320, 348, 379, 413, 450):
                x = []
                for rep in range(5):
                    ds = h[f"{temp}/{rep}/coords"]
                    if len(ds) < 400 or ds.shape[1:] != (len(lines), 3):
                        raise ValueError((d, temp, rep, ds.shape))
                    raw = ds[4:400:10][:, ca].astype(np.float32) / 10
                    if (
                        not np.isfinite(raw).all()
                        or np.linalg.norm(np.diff(raw, axis=1), axis=2).max() >= 0.45
                    ):
                        raise ValueError("broken chain")
                    x.append(raw)
                arrays[f"{d}_{temp}"] = np.stack(x)
        ledger.append(
            dict(
                domain=d,
                temperatures=5,
                runs=25,
                frames_per_run=40,
                spacing_ns=10,
                valid_structure=1,
                valid_population=0,
                valid_force=0,
                valid_time=0,
                training=0,
                unit="nm",
                wall_s=perf_counter() - t,
                cpu_s=process_time() - c,
            )
        )
    np.savez_compressed(dest / "heldout.npz", **arrays)
    table(dest / "costs.csv", ledger)


if __name__ == "__main__":
    extract(*map(Path, sys.argv[1:]))
