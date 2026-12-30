"""Blind numerical reference definitions locked in protocol.json."""

from pathlib import Path

import numpy as np

CENTERS = np.array([-60, 60, 180])


def mapping(path: Path):
    atom_names = {}
    residue_names = {}
    for index, line in enumerate(
        s for s in path.read_text().splitlines() if s.startswith("ATOM  ")
    ):
        site = int(line[22:26])
        residue_names[site] = line[17:20].strip()
        atom_names.setdefault(site, {})[line[12:16].strip()] = index
    assert sorted(residue_names) == list(range(1, 36))
    rows = []
    for i in range(4, 33):
        res = residue_names[i]
        if res in ("GLY", "ALA", "PRO"):
            continue
        atoms = atom_names[i]
        fourth = next(a for a in ("CG", "OG", "OG1", "CG1", "SG") if a in atoms)
        quad = [atoms[a] for a in ("N", "CA", "CB", fourth)]
        rows.append((i, res, fourth, quad))
    return rows, [atom_names[i]["CA"] for i in range(1, 36)]


def torsion(xyz):
    n, a, b, g = np.moveaxis(xyz, -2, 0)
    axis = b - a
    axis /= np.linalg.norm(axis, axis=-1, keepdims=True)
    left, right = n - a, g - b
    left -= (axis * left).sum(axis=-1, keepdims=True) * axis
    right -= (axis * right).sum(axis=-1, keepdims=True) * axis
    ang = np.rad2deg(
        np.arctan2((np.cross(axis, left) * right).sum(axis=-1), (left * right).sum(axis=-1))
    )
    assert np.isfinite(ang).all()
    return ang


def distance(angle, center):
    return np.abs((angle - center + 180) % 360 - 180)


def nearest(angles):
    return CENTERS[np.argmin(distance(angles[..., None], CENTERS), axis=-1)]


def qualifying(series, center, length=26, outer=45):
    """All nonzero-time windows as boolean mask; no occupancy across gaps."""
    d = distance(series[1:], center)
    if len(d) < length:
        return np.zeros(0, dtype=bool)
    windows = np.lib.stride_tricks.sliding_window_view(d, length)
    return (windows.max(axis=1) <= outer) & ((windows <= 30).sum(axis=1) * 5 >= length * 4)


def support(angles, center, length=26, outer=45):
    return [
        i + 1 for i, series in enumerate(angles) if qualifying(series, center, length, outer).any()
    ]


def examples(series, center, length=26):
    windows = np.flatnonzero(qualifying(series, center, length)) + 1
    if len(windows) == 0:
        return None
    start = int(windows[0])
    frame = start + int(distance(series[start : start + length], center).argmin())
    return start, frame
