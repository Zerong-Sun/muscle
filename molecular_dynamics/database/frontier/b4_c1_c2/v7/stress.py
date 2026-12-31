"""Post hoc chirality and orientation sensitivity. No threshold or model refitting."""

import argparse
import sys
from pathlib import Path
from time import perf_counter

import common as c
import evaluate as e
import numpy as np

BASE = c.D / "b1/v2/physical"


def flips(x):
    ref = np.array([[float(row[j : j + 8]) for j in (30, 38, 46)] for row in c.lines])
    groups = {}
    for k, row in enumerate(c.lines):
        groups.setdefault(row[17:26].strip(), {})[row[12:16].strip()] = k
    result = []
    for label, g in groups.items():
        if not all(atom in g for atom in ("N", "CA", "C", "CB")):
            continue
        take = [g[atom] for atom in ("N", "CA", "C", "CB")]

        def volume(z, take=take):
            n, a, b, d = np.moveaxis(z[..., take, :], -2, 0)
            return np.linalg.det(np.stack([n - a, b - a, d - a], axis=-2))

        v = volume(x) * np.sign(volume(ref))
        for i, j, k, t in np.argwhere(v <= 0):
            result.append(
                dict(path=i, node=j, repeat=k, frame=t, site=label, signed_volume_nm3=v[i, j, k, t])
            )
    return result


def project(out, dest):
    import mdtraj as md

    sys.path.insert(0, str(c.HERE))
    from score import features

    start = perf_counter()
    atoms = c.read(BASE / "inputs/starts.json")["atoms"]
    top = md.Topology()
    ch = top.add_chain()
    idx = -1
    for name, j, label, symbol in atoms:
        if idx != j:
            residue = top.add_residue(label, ch)
            idx = j
        top.add_atom(name, md.element.get_by_symbol(symbol), residue)
    rot = BASE / "rotation/frozen.json"
    assert c.digest(rot) == rot.with_suffix(".sha256").read_text().split()[0]
    matrices = np.array([r["matrix"] for r in c.read(rot)["rotations"]])
    np.testing.assert_allclose(np.linalg.det(matrices), 1)
    xyz, _, _ = e.verify_md(out)
    raw = xyz[:, [0, 4], :, 1:].reshape(-1, 799, 3)
    x = raw.astype(float)
    center = x.mean(1, keepdims=True)
    area = []
    for r in matrices:
        moved = ((x - center) @ r + center).astype("f4")
        area.append(features(moved * 10, top))
    np.savez_compressed(dest / "rotation.npz", geometry=np.array(area))
    c.dump(
        dest / "cost.json",
        dict(
            script=c.digest(Path(__file__)),
            rotations=c.digest(rot),
            archive=c.digest(dest / "rotation.npz"),
            project_s=perf_counter() - start,
        ),
    )


def audit(out, archive, dest):
    xyz, _, _ = e.verify_md(out)
    changes = flips(xyz.astype(float))
    assert len(changes) == int(e.chirality(xyz).sum())
    e.table(dest / "flips.csv", changes)
    with np.load(out / "bridges.npz") as z:
        direction = z["direction"]
        raw = z["raw"]
    assert not e.chirality(raw).any()
    with np.load(out / "analysis/reference.npz") as x:
        features = x["geometry"][40:].reshape(8, 5, 2, 6, 96)[:, [0, 4], :, 1:].reshape(-1, 96)
    with np.load(archive / "rotation.npz") as x:
        all_features = np.concatenate([features[None], x["geometry"]])
    model = c.model()
    q = (all_features / e.SCALE @ model["weight"] + model["offset"]).reshape(-1, 8, 2, 2, 5)
    signed = q * direction[None, :, None, None, None] * np.array([-1, 1])[None, None, :, None, None]
    accepted = (signed.min(-1) > 0.10) & (signed[..., -1] >= 0.60)
    rows = []
    for r in range(len(signed)):
        rows.append(
            dict(
                orientation=r,
                both_ok=int(accepted[r].all(axis=(1, 2)).sum()),
                max_abs_delta=float(np.abs(q[r] - q[0]).max()),
                weakest_terminal=float(signed[r, :, 1, :, -1].min()),
                failed_paths="|".join(map(str, np.where(~accepted[r].all(axis=(1, 2)))[0])),
            )
        )
    e.table(dest / "orientations.csv", rows)
    bonds = np.loadtxt(c.DATA / (c.CODE + ".bonds"), dtype=int)
    i, j = bonds[np.isin(bonds, c.heavy).all(axis=1)].T

    def shortest(z):
        return np.linalg.norm(z[..., i, :] - z[..., j, :], axis=-1).min(-1)

    lengths = shortest(raw)
    minimum = shortest(xyz)
    observations = []
    for i, j in np.ndindex(8, 5):
        observations.append(
            dict(
                path=i,
                node=j,
                shortest_heavy_bond_raw_nm=lengths[i, j],
                shortest_after_min_nm=minimum[i, j, :, 0].min(),
                minimized_ca_inversions=e.chirality(xyz[i, j, :, 0]).sum(),
                observed_ca_inversions=e.chirality(xyz[i, j, :, 1:]).sum(),
            )
        )
    e.table(dest / "bonds.csv", observations)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("out", type=Path)
    parser.add_argument("dest", type=Path)
    args = parser.parse_args()
    args.dest.mkdir(exist_ok=False)
    project(args.out, args.dest)
    audit(args.out, args.dest, args.dest)
