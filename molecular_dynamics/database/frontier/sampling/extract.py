"""Optional source rebuild for the compressed contact observations (requires h5py)."""
import csv
import hashlib
from pathlib import Path
import subprocess

import h5py
import numpy as np

BASE = Path(__file__).resolve().parent
CACHE = BASE / ".scratch"
REV = "5e3ed8aec62b689e01751db16275fdcdbc39e47f"
URL = "https://huggingface.co/datasets/compsciencelab/mdCATH/resolve/"
TEMPS = (320, 348, 379, 413, 450)
N = 400


def checked_file(item):
    domain = item["domain"]
    f = CACHE / (domain + ".h5")
    if not f.exists():
        subprocess.run(["curl", "-fLSs", "--retry", "2", "-o", str(f),
                        f"{URL}{REV}/data/mdcath_dataset_{domain}.h5"], check=True)
    h = hashlib.sha256()
    with f.open("rb") as reader:
        for block in iter(lambda: reader.read(1048576), b""):
            h.update(block)
    assert h.hexdigest() == item["sha256"] and f.stat().st_size == int(item["bytes"])
    return f


def extract(domain, data):
    # Å throughout. Use C-alpha pairs at least four residues apart on one continuous chain.
    atoms = [l for l in data["pdbProteinAtoms"][()].decode().splitlines()
             if l.startswith(("ATOM", "HETATM"))]
    ca = [k for k, line in enumerate(atoms) if line[12:16].strip() == "CA"]
    assert len(atoms) == data.attrs["numProteinAtoms"]
    assert len(ca) == data.attrs["numResidues"] and data.attrs["numChains"] == 1
    geom = np.array([[float(atoms[k][j:j+8]) for j in (30, 38, 46)] for k in ca])
    i, j = np.triu_indices(len(ca), k=4)
    def distances(x):
        assert np.isfinite(x).all()
        assert np.max(np.linalg.norm(np.diff(x, axis=-2), axis=-1)) < 4.5
        return np.linalg.norm(x[..., i, :] - x[..., j, :], axis=-1)
    ref = distances(geom)
    y = np.empty((5, 5, N, len(i)), dtype=bool)
    lengths = []
    for t, temp in enumerate(TEMPS):
        for r in range(5):
            xyz = data[f"{temp}/{r}/coords"]
            assert xyz.shape[0] >= N and xyz.shape[1:] == (len(atoms), 3)
            lengths.append(xyz.shape[0])
            y[t, r] = distances(xyz[:N].astype(float)[:, ca]) < 8.
    print(domain, len(ca), min(lengths), max(lengths), y.shape)
    return {domain+"_r": ref, domain+"_ij": np.stack((i, j)).astype(np.uint16)+1,
            domain+"_bits": np.packbits(y, axis=-1)}


if __name__ == "__main__":
    CACHE.mkdir(exist_ok=True)
    out = {}
    with (BASE / "source.csv").open() as src:
        for row in csv.DictReader(src):
            name = row["domain"]
            with h5py.File(checked_file(row), "r") as h:
                out.update(extract(name, h[name]))
    np.savez_compressed(BASE / "observations.npz", **out)
