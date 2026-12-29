"""Additional mdCATH panels, using the very same quantization and geometry as B1 v1."""

import argparse
import csv
import json
import sys
import time
from pathlib import Path

import h5py
import mdtraj
import numpy as np

BASE = Path(__file__).resolve().parent
sys.path.insert(0, str(BASE.parents[1] / "v1"))
import features as f  # noqa: E402

SOURCE = BASE.parents[2] / "d1/v2/transfer/external.csv"


def extract(raw, dest, domain):
    start = time.perf_counter(), time.process_time()
    plan = json.loads((BASE / "plan.json").read_text())
    if domain not in plan["domains"]:
        raise ValueError(domain)
    with SOURCE.open() as stream:
        (row,) = (v for v in csv.DictReader(stream) if v["domain"] == domain)
    archive = dest / (domain + ".npz")
    dest.mkdir(exist_ok=True, parents=True)
    path = raw / (domain + ".h5")
    f.require(
        not archive.exists()
        and path.stat().st_size == int(row["bytes"])
        and f.checksum(path) == row["sha256"],
        domain,
    )
    with h5py.File(path) as h:
        group = h[domain]
        top = f.topology(group)
        n = top.n_residues
        f.require(n == int(row["n"]), "length")
        i, j = np.triu_indices(n, k=4)
        lines = group["pdbProteinAtoms"][()].decode().splitlines()
        ref = np.array(
            [
                [float(s[k : k + 8]) for k in (30, 38, 46)]
                for s in lines
                if s.startswith(("ATOM", "HETATM")) and s[12:16].strip() == "CA"
            ]
        )
        keep = np.linalg.norm(ref[i] - ref[j], axis=1) < 9.5
        i, j = i[keep], j[keep]
        geom = np.empty((5, 5, 400, len(f.scales())), np.int16)
        bits = np.empty((5, 5, 400, (len(i) + 7) // 8), np.uint8)
        for t, temp in enumerate(plan["temperature_K"]):
            for r in range(5):
                xyz = group[f"{temp}/{r}/coords"][:400]
                f.require(xyz.shape == (400, top.n_atoms, 3) and np.isfinite(xyz).all(), "frames")
                sasa = f.exposure(mdtraj.Trajectory(xyz / 10, top))
                x, ca = f.geometry(xyz, top, sasa)
                f.require(np.linalg.norm(np.diff(ca, axis=1), axis=-1).max() < 4.5, "broken chain")
                z = np.rint(x * f.scales())
                f.require(np.isfinite(z).all() and abs(z).max() < 32768, "overflow")
                geom[t, r] = z.astype(np.int16)
                bits[t, r] = np.packbits(np.linalg.norm(ca[:, i] - ca[:, j], axis=-1) < 8, axis=-1)
            print(domain, temp, "OK", flush=True)
    np.savez_compressed(
        archive,
        geometry=geom,
        contacts=bits,
        ij=np.stack([i, j]) + 1,
        n=n,
        temperatures=plan["temperature_K"],
        replicas=np.arange(5),
        frames=np.arange(400),
    )
    record = dict(
        **row,
        plan=f.checksum(BASE / "plan.json"),
        extraction=f.checksum(Path(__file__)),
        archive_sha256=f.checksum(archive),
        numpy=np.__version__,
        mdtraj=mdtraj.__version__,
        h5py=h5py.__version__,
        geometry=len(f.scales()),
        contacts=len(i),
        wall_s=time.perf_counter() - start[0],
        cpu_s=time.process_time() - start[1],
        gpu_hours=0,
    )
    (dest / (domain + ".json")).write_text(json.dumps(record, indent=2) + "\n")


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("source", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("domain")
    args = p.parse_args()
    extract(args.source, args.output, args.domain)
