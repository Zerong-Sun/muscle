"""Offline reproduction and independent verification of the frozen benchmark targets."""

import csv
import math
import sys
import tempfile
from pathlib import Path

import numpy as np
from adjudicate import CONFIG, DATA, HERE, START, adjudicate, digest
from extract import first_model
from rotamers import mapping

SEALED = HERE / "sealed"


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def hashes(path):
    lines = path.read_text().splitlines()
    assert lines
    for line in lines:
        expected, relative = line.split("  ", 1)
        dest = (HERE / relative).resolve()
        assert dest.is_relative_to(HERE)
        if digest(dest) != expected:
            raise ValueError(f"Changed file: {relative}")


def angle_standard(xyz):
    """Independent plane-normal expression, different from the projected-vector method."""
    v, w, u = np.moveaxis(np.diff(xyz, axis=-2), -2, 0)
    p = np.cross(v, w)
    q = np.cross(w, u)
    y = np.sum(np.cross(p, q) * w, axis=-1) / np.linalg.norm(w, axis=-1)
    x = np.sum(p * q, axis=-1)
    return np.degrees(np.arctan2(y, x))


def qualifies(angles, center):
    # Independent run counter instead of vectorizing the overlapping windows.
    distance = [abs(math.remainder(float(x) - center, 360.0)) for x in angles[1:]]
    streak, inner = 0, 0
    for i, d in enumerate(distance):
        streak = streak + 1 if d <= 45 else 0
        inner += int(d <= 30)
        if i >= 26:
            inner -= int(distance[i - 26] <= 30)
        if streak >= 26 and inner >= 21:
            return True
    return False


def coordinates(path):
    return (
        np.array(
            [
                [float(s[j : j + 8]) for j in (30, 38, 46)]
                for s in path.read_text().splitlines()
                if s.startswith("ATOM  ")
            ]
        )
        * 0.1
    )


def check_labels(directory):
    sites, _ = mapping(START)
    targets = read(directory / "targets.csv")
    with np.load(directory / DATA / "samples.npz") as d:
        atoms = d["atoms_zero_based"]
        indices = np.searchsorted(atoms, np.array([s[-1] for s in sites]))
        q = d["coords_nm"][:, :, indices, :]
        angle = angle_standard(q)
        error = np.abs((angle - d["chi1_deg"] + 180) % 360 - 180)
        assert np.max(error) < 1e-9
        valid = set()
        expected_candidates = set()
        for j, (site, *_) in enumerate(sites):
            initial = min(
                (-60, 60, 180), key=lambda c, j=j: abs(math.remainder(angle[0, 0, j] - c, 360.0))
            )
            for c in (-60, 60, 180):
                if c == initial:
                    continue
                expected_candidates.add((site, c))
                if sum(qualifies(run, c) for run in angle[:, :, j]) >= 2:
                    valid.add((site, c))
        assert {(int(r["site"]), int(r["state"])) for r in targets} == valid
        assert len(targets) == len(valid)
        candidates = read(directory / "candidates.csv")
        assert len(candidates) == len(expected_candidates)
        assert {(int(r["site"]), int(r["state"])) for r in candidates} == expected_candidates
        for i, r in enumerate(targets):
            full = d["representatives_nm"][i]
            rounded = coordinates(directory / r["pdb"])
            assert np.abs(rounded - full).max() <= 0.00005000001
            quad = next(s[-1] for s in sites if s[0] == int(r["site"]))
            chi = angle_standard(rounded[quad])
            assert abs(math.remainder(chi - float(r["chi1_deg"]), 360.0)) < 0.5
            assert abs(math.remainder(chi - int(r["state"]), 360.0)) < 31
    return len(valid)


def verify(checkpoints=None):
    for file in ("preregistered.sha256", "amended.sha256", "seal.sha256"):
        hashes(HERE / file)
    assert first_model() == START.read_bytes()
    ledger = read(SEALED / DATA / "costs.csv")
    assert len(ledger) == 4 and len({r["system_sha256"] for r in ledger}) == 1
    assert len({r[k] for r in ledger for k in ("noise", "velocity")}) == 8
    for row, spec in zip(ledger, CONFIG["replicas"], strict=True):
        assert all(int(row[k]) == v for k, v in spec.items())
        assert int(row["saved"]) == 501 and int(row["steps"]) == 50000
        assert int(row["cpu_threads"]) == 1
        if checkpoints is not None:
            assert digest(checkpoints / f"rep{row['id']}.npz") == row["raw_sha256"]
    with tempfile.TemporaryDirectory() as tmp:
        scratch = Path(tmp)
        adjudicate(SEALED / DATA, scratch)
        for file in scratch.rglob("*"):
            if file.is_file():
                assert digest(file) == digest(SEALED / file.relative_to(scratch)), file
    n = check_labels(SEALED)
    print(f"OK: four references, {n} targets. SHA-256 {digest(HERE / 'seal.sha256')}")


if __name__ == "__main__":
    verify(Path(sys.argv[1]) if len(sys.argv) > 1 else None)
