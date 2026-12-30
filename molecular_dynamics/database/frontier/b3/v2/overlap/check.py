"""Compare public A coordinates and public chain digests. No scoring code or labels."""

import argparse
import csv
import hashlib
import io
import json
from collections import Counter
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
A1 = HERE / "../../../a1/v1/results/2026-12-29/run-01/public/split.json"
B3 = {
    "panel": HERE / "../../v1/panel/public",
    "replication": HERE / "../../v1/replication/public",
    "midrange": HERE / "../../v1/midrange/public",
    "heldout": HERE / "../heldout/public",
}


def sha(data):
    return hashlib.sha256(data).hexdigest()


def geometry(a, b):
    """Compare ordered Cα coordinates under proper rigid alignment, in nm."""
    x = a - a.mean(0)
    y = b - b.mean(0)
    u, _, vt = np.linalg.svd(x.T @ y)
    u[:, -1] *= np.sign(np.linalg.det(u @ vt))
    delta = np.linalg.norm(x @ u @ vt - y, axis=1)
    return np.sqrt(np.mean(delta**2)), delta.max()


def public_inputs():
    data = json.loads(A1.read_text())
    if (data["version"], data["unit"], data["representation"]) != ("A1.v1", "nm", "CA"):
        raise ValueError("unexpected A1 schema")
    inputs = {}
    for item in data["cases"]:
        if item["task"] != "discovery":
            continue
        coords = np.array(item["a_nm"], dtype=np.float64)
        whole = item["sequence"]
        index = item["residue_ids"]
        if not (len(index) == len(coords) and 1 <= min(index) <= max(index) <= len(whole)):
            raise ValueError("invalid public residue mapping")
        observed = "".join(whole[i - 1] for i in index)
        inputs["A1", item["id"]] = coords, sha(whole.encode()), sha(observed.encode())
    if len(inputs) != 12:
        raise ValueError("A1 discovery count changed")
    with (HERE / "chain_hashes.csv").open() as handle:
        chains = {r["id"]: r for r in csv.DictReader(handle)}
    for group, folder in B3.items():
        for file in sorted(folder.glob("*.npy")):
            row = chains.pop(file.stem)
            if sha(file.read_bytes()) != row["a_sha256"]:
                raise ValueError(f"changed A: {file.stem}")
            coords = np.load(file, allow_pickle=False)
            if len(coords) != int(row["last"]) - int(row["first"]) + 1:
                raise ValueError("public range mismatch")
            inputs[group, file.stem] = coords, row["seq_sha256"], row["observed_sha256"]
    if chains or len(inputs) != 34:
        raise ValueError("B3 inputs changed")
    return inputs


def audit():
    records = public_inputs()
    buf = io.StringIO()
    out = csv.writer(buf, lineterminator="\n")
    out.writerow(
        [
            "new",
            "group",
            "prior",
            "n_new",
            "n_prior",
            "same_sequence",
            "same_observed",
            "same_coordinates",
            "same_rigid",
            "rmsd_nm",
            "inner_rmsd_nm",
            "inner_max_nm",
            "near_control",
        ]
    )
    for (group, case), (a, full, obs) in records.items():
        if group != "heldout":
            continue
        for (source, other), (b, s, t) in records.items():
            if source == "heldout":
                continue
            values = [0, 0, "", "", "", 0]
            if a.shape == b.shape:
                rmsd, largest = geometry(a, b)
                core, peak = geometry(a[3:-3], b[3:-3])
                values = [
                    int(np.array_equal(a, b)),
                    int(largest <= 1e-6),
                    f"{rmsd:.9f}",
                    f"{core:.9f}",
                    f"{peak:.9f}",
                    int(core <= 0.03 and peak < 0.10),
                ]
            out.writerow(
                [case, source, other, len(a), len(b), int(full == s), int(obs == t), *values]
            )
    return buf.getvalue()


def verify_fastas(folder):
    with (HERE / "chain_hashes.csv").open() as stream:
        for row in csv.DictReader(stream):
            lines = (folder / (row["id"] + ".fasta")).read_text().splitlines()
            if not lines[0].startswith(">" + row["pdb_chain"] + "|"):
                raise ValueError("different starting chain")
            seq = "".join(lines[1:])
            observed = seq[int(row["first"]) - 1 : int(row["last"])]
            if (
                sha(seq.encode()) != row["seq_sha256"]
                or sha(observed.encode()) != row["observed_sha256"]
            ):
                raise ValueError("changed public chain " + row["id"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--preview", action="store_true")
    parser.add_argument("--fastas", type=Path, help="optional public A FASTA files named by case")
    args = parser.parse_args()
    if args.fastas:
        verify_fastas(args.fastas)
    result = audit()
    if args.preview:
        print(result, end="")
    else:
        if result != (HERE / "pairs.csv").read_text():
            raise AssertionError("different public-A comparisons")
        rows = list(csv.DictReader(io.StringIO(result)))
        if Counter(r["group"] for r in rows) != {
            "A1": 120,
            "panel": 50,
            "replication": 40,
            "midrange": 30,
        }:
            raise AssertionError("panel sizes changed")
        print("Public inputs and 240 cross-panel comparisons verified.")
