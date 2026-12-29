"""Extract only input atoms and bonds. The prediction process never opens an HDF5 file."""

import csv
import hashlib
from pathlib import Path
import sys
from time import perf_counter, process_time
import h5py
import numpy as np

HERE = Path(__file__).resolve().parent


def extract(out, cache, d):
    start, cpu = perf_counter(), process_time()
    with (HERE / "external.csv").open() as stream:
        row = next(r for r in csv.DictReader(stream) if r["domain"] == d)
    p = cache / (d + ".h5")
    with p.open("rb") as stream:
        if (
            p.stat().st_size != int(row["bytes"])
            or hashlib.file_digest(stream, "sha256").hexdigest() != row["sha256"]
        ):
            raise ValueError("source mismatch")
    with h5py.File(p) as f:
        h = f[d]
        pdb = h["pdbProteinAtoms"][()].decode()
        lines = [l for l in pdb.splitlines() if l.startswith(("ATOM", "HETATM"))]
        ca = [k for k, l in enumerate(lines) if l[12:16].strip() == "CA"]
        if (
            len(ca) != h.attrs["numResidues"]
            or len(ca) != int(row["n"])
            or h.attrs["numChains"] != 1
        ):
            raise ValueError("chain")
        psf = h["psf"][()].decode()
    atoms = psf.split("!NATOM")[1].splitlines()[1 : len(lines) + 1]
    if not all(a.split()[4] == l[12:16].strip() for a, l in zip(atoms, lines, strict=True)):
        raise ValueError("atom order")
    text = psf.split("!NBOND")[1].split("!")[0].splitlines()[1:-1]
    bonds = np.array(" ".join(text).split(), dtype=int).reshape(-1, 2) - 1
    keep = (bonds < len(lines)).all(1)
    if ((bonds < len(lines)).any(1) & ~keep).any():
        raise ValueError("outside bond")
    out.mkdir(parents=True, exist_ok=True)
    with (out / (d + ".bonds")).open("x") as stream:
        np.savetxt(stream, bonds[keep], fmt="%d")
    with (out / (d + ".pdb")).open("x") as stream:
        stream.write(pdb)
    print(
        d,
        len(lines),
        len(ca),
        perf_counter() - start,
        process_time() - cpu,
        h5py.__version__,
        np.__version__,
    )


if __name__ == "__main__":
    extract(Path(sys.argv[1]), Path(sys.argv[2]), sys.argv[3])
