"""Evaluator only. Reconstruct both sides from the pinned PDB sources."""

import argparse
import csv
import hashlib
import subprocess
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent


def extract(raw, code):
    chain, model = code[0], int(code[1:])
    names, positions, indices = [], [], []
    current = 1
    for line in raw.decode("ascii").splitlines():
        if line.startswith("MODEL "):
            current = int(line[6:])
        if current != model:
            continue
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
    spacing = np.linalg.norm(np.diff(xyz, axis=0), axis=1)
    if np.any((spacing < 0.28) | (spacing > 0.40)):
        raise ValueError("unexpected C-alpha spacing")
    return indices, names, xyz


def source_file(source, row):
    if source is None:
        data = subprocess.check_output(
            ["curl", "-fsSL", "--max-time", "45", "--retry", "3", row["download"]]
        )
    else:
        data = (source / (row["pdb"] + ".pdb")).read_bytes()
    if hashlib.sha256(data).hexdigest() != row["sha256"]:
        raise ValueError("PDB file changed: " + row["pdb"])
    return data


def prepare(source, out):
    with (HERE / "sources.csv").open() as handle:
        raw = {row["pdb"]: source_file(source, row) for row in csv.DictReader(handle)}
    pending = {}
    with (HERE / "cases.csv").open() as handle:
        for row in csv.DictReader(handle):
            data = raw[row["pdb"]]
            a = extract(data, row["start"])
            b = extract(data, row["target"])
            # Only B is cropped. The input cannot reveal missing residues in B.
            lo = b[0].index(a[0][0])
            b = tuple(v[lo : lo + len(a[0])] for v in b)
            if a[:2] != b[:2]:
                raise ValueError("sequence or numbering mismatch")
            for space, trace in (("public", a), ("sealed", b)):
                pending[out / space / (row["case"] + ".npy")] = trace[-1]
    out.mkdir(parents=True, exist_ok=False)
    for path, xyz in pending.items():
        path.parent.mkdir(exist_ok=True)
        with path.open("xb") as file:
            np.save(file, xyz, allow_pickle=False)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="new, previously absent directory")
    parser.add_argument("--source", type=Path, help="local directory of pinned PDB files")
    args = parser.parse_args()
    prepare(args.source, args.output)
