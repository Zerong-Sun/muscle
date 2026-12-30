"""Independent evaluator only. Rebuild A and B from pinned coordinate files."""

import argparse
import csv
import hashlib
import io
import subprocess
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
# Case, A, B, group (structural only). PDB ID followed by author chain.
PANEL = (
    ("q01", "1GUD.A", "1GUD.B", "positive"),
    ("q02", "1UBQ.A", "1UBI.A", "control"),
    ("q03", "1R2R.C", "1R2R.B", "positive"),
    ("q04", "1BA2.A", "1BA2.B", "positive"),
    ("q05", "1EJG.A", "3NIR.A", "control"),
)


def digest(data):
    return hashlib.sha256(data).hexdigest()


def extract(file, chain):
    names, positions, indices = [], [], []
    for line in file.decode("ascii").splitlines():
        if line.startswith("ENDMDL"):
            break
        if (
            line.startswith("ATOM  ")
            and line[21] == chain
            and line[12:16] == " CA "
            and line[16] in " A"
        ):
            if line[26] != " ":
                raise ValueError("insertion code")
            indices.append(int(line[22:26]))
            names.append(line[17:20])
            positions.append([float(line[i : i + 8]) / 10.0 for i in (30, 38, 46)])
    xyz = np.array(positions)
    if not indices or not np.all(np.diff(indices) == 1):
        raise ValueError("missing or duplicated residue")
    if not np.all(np.abs(np.linalg.norm(np.diff(xyz, axis=0), axis=1) - 0.38) <= 0.02):
        raise ValueError("unexpected C-alpha spacing")
    return indices, names, xyz


def prepare(source, out):
    raw = {}
    with (HERE / "sources.csv").open() as handle:
        for row in csv.DictReader(handle):
            pdb = row["pdb"]
            if source is None:
                data = subprocess.check_output(
                    ["curl", "-fsSL", "--max-time", "45", "--retry", "3", row["download"]]
                )
            else:
                data = (source / f"{pdb}.pdb").read_bytes()
            if digest(data) != row["sha256"]:
                raise ValueError(f"Source file changed: {pdb}")
            raw[pdb] = data
    pending = {}
    out.mkdir(parents=True, exist_ok=False)
    for case, start, target, _ in PANEL:
        a = extract(raw[start[:4]], start[-1])
        b = extract(raw[target[:4]], target[-1])
        if a[:2] != b[:2]:
            raise ValueError("sequence or numbering mismatch")
        for space, trace in (("public", a), ("sealed", b)):
            stream = io.BytesIO()
            np.save(stream, trace[-1], allow_pickle=False)
            pending[out / space / f"{case}.npy"] = stream.getvalue()
    for path, data in pending.items():
        path.parent.mkdir(exist_ok=True)
        path.write_bytes(data)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="new, previously absent directory")
    parser.add_argument("--source", type=Path, help="local directory of pinned PDB files")
    args = parser.parse_args()
    prepare(args.source, args.output)
