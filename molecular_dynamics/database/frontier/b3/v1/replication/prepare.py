"""Independent evaluator only. Rebuild A and B from pinned coordinate files."""

import argparse
import csv
import hashlib
import io
import subprocess
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
# ID, starting PDB, hidden PDB, target model number. All starts use A, model 1.
PANEL = (
    ("x01", "1NMV", "1NMV", 2),
    ("x02", "193L", "1IEE", 1),
    ("x03", "4AKE", "1AKE", 1),
    ("x04", "1CLL", "1CFD", 1),
)


def digest(data):
    return hashlib.sha256(data).hexdigest()


def extract(file, model=1):
    names, positions, indices = [], [], []
    current = 1
    for line in file.decode("ascii").splitlines():
        if line.startswith("MODEL "):
            current = int(line[6:])
        if current != model:
            continue
        if line.startswith("ENDMDL"):
            break
        if (
            line.startswith("ATOM  ")
            and line[21] == "A"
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
    spacing = np.linalg.norm(np.diff(xyz, axis=0), axis=1)
    if np.any((spacing < 0.28) | (spacing > 0.40)):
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
    for case, start, target, model in PANEL:
        a = extract(raw[start])
        b = extract(raw[target], model)
        # A fixes the span. Never truncate A to match missing sites in B.
        if a[0] != b[0]:
            lo = b[0].index(a[0][0])
            b = tuple(values[lo : lo + len(a[0])] for values in b)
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
