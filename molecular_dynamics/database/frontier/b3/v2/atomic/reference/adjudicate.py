"""Reference-only, NumPy-based adjudication. Has no access to candidate predictions."""

import csv
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
from rotamers import CENTERS, distance, examples, mapping, nearest, qualifying, support, torsion

HERE = Path(__file__).resolve().parent
START = HERE / "public" / "start.pdb"
CONFIG = json.loads((HERE / "protocol.json").read_text())
DATA = Path("results/2026-12-29/r01")
DT = 0.2


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def table(path, rows, header=None):
    with path.open("x", newline="") as f:
        out = csv.DictWriter(f, fieldnames=header or list(rows[0]), lineterminator="\n")
        out.writeheader()
        out.writerows(rows)


def independent(paths):
    if not np.isfinite(paths).all():
        raise ValueError("Nonfinite coordinates")
    if not np.array_equal(paths[:, 0], np.broadcast_to(paths[0, 0], paths[:, 0].shape)):
        raise ValueError("Replica initial coordinates differ")
    for i in range(len(paths)):
        for j in range(i):
            if np.array_equal(paths[i, 1], paths[j, 1]):
                raise ValueError("Duplicate post-launch frame")


def tests():
    # Check orientation, cyclic wrapping, and boundary cases of the frozen protocol.
    xyz = []
    for a in CENTERS:
        theta = np.deg2rad(a)
        xyz.append([[1, 0, 0], [0, 0, 0], [0, 0, 1], [np.cos(theta), np.sin(theta), 1]])
    assert np.allclose(torsion(np.array(xyz)), CENTERS)
    assert np.all(nearest(np.array([-179.0, 179.0, -60.0, 60.0])) == [180, 180, -60, 60])
    exact = np.r_[[-60], np.full(26, 60.0)]
    valid = qualifying(exact, 60).item()
    assert valid and not qualifying(exact[:-1], 60).any()
    assert not qualifying(np.full(100, -60.0), 60).any()
    jitter = np.tile([-1.0, 1.0], 50)
    assert not qualifying(jitter, 60).any()
    partial = exact.copy()
    partial[1:6] = 102.0
    assert qualifying(partial, 60).item()
    partial[6] = 102.0
    assert not qualifying(partial, 60).item()
    pair = np.stack([exact, exact + np.r_[0.0, np.ones(26)]])
    assert support(pair, 60) == [1, 2]
    try:
        independent(np.stack([exact, exact]))
    except ValueError as e:
        assert "Duplicate" in str(e)
    else:
        raise AssertionError("Duplicate references were accepted")
    return [
        dict(control=label, outcome="pass")
        for label in (
            "angle_sign",
            "wrap_180",
            "exact_26",
            "short_25",
            "constant_A",
            "jitter_boundary",
            "inner_count_21",
            "inner_count_20",
            "two_supports",
            "copy_rejected",
        )
    ]


def cohorts(angles, sites):
    candidates, evidence, targets, labels = [], [], [], []
    rng = np.random.default_rng(20261229)
    shuffled = angles.copy()
    for trajectory in shuffled:
        rng.shuffle(trajectory[1:], axis=0)
    for j, (site, residue, fourth, quad) in enumerate(sites):
        chi = angles[:, :, j]
        angle0 = float(chi[0, 0])
        state_a = int(nearest(np.array(angle0)))
        labels.append(
            dict(
                site=site,
                residue=residue,
                atom4=fourth,
                indices_zero_based=" ".join(map(str, quad)),
                chi_a_deg=round(angle0, 6),
                a_state=state_a,
                distance_deg=round(float(distance(angle0, state_a)), 6),
            )
        )
        for state in CENTERS:
            if state == state_a:
                continue
            refs = support(chi, state)
            main = len(refs) >= 2
            key = dict(site=site, state=int(state), residue=residue, a_state=state_a)
            for i, series in enumerate(chi):
                windows = np.flatnonzero(qualifying(series, state)) + 1
                evidence.append(
                    dict(
                        **key,
                        replica=i + 1,
                        n_windows=len(windows),
                        first_start_ps=round(windows[0] * DT, 1) if windows.size else "",
                        first_end_ps=round((windows[0] + 25) * DT, 1) if windows.size else "",
                        within_45_deg=int((distance(series[1:], state) <= 45).sum()),
                    )
                )
            candidates.append(
                dict(
                    **key,
                    status="target" if main else "unknown",
                    references=len(refs),
                    refs_2ps=len(support(chi, state, 11)),
                    refs_10ps=len(support(chi, state, 51)),
                    refs_40deg=len(support(chi, state, 26, 40)),
                    refs_shuffled=len(support(shuffled[:, :, j], state)),
                )
            )
            if main:
                rep = refs[0]
                first, index = examples(chi[rep - 1], state)
                targets.append(
                    dict(
                        **key,
                        references=len(refs),
                        replica_ids=" ".join(map(str, refs)),
                        example_replica=rep,
                        example_frame=index,
                        example_ps=round(index * DT, 1),
                        window_start_ps=round(first * DT, 1),
                        chi1_deg=round(float(chi[rep - 1, index]), 6),
                        pdb=f"representatives/site{site}_{state}.pdb",
                    )
                )
    return labels, candidates, evidence, targets


def angles_for(atoms, xyz):
    sites, ca = mapping(START)
    quad = np.array([s[-1] for s in sites])
    assert np.array_equal(np.unique(np.r_[quad.ravel(), ca]), atoms)
    independent(xyz)
    indices = np.searchsorted(atoms, quad)
    return sites, torsion(xyz[:, :, indices, :])


def render_pdb(coords, target):
    header = (
        f"REMARK REFERENCE VILLIN SITE {target['site']} CHI1 {target['state']} DEG, "
        f"REPLICA {target['example_replica']} FRAME {target['example_frame']}\n"
    )
    lines = [s for s in START.read_text().splitlines() if s.startswith("ATOM")]
    assert coords.shape == (len(lines), 3)
    for i, (x, y, z) in enumerate(coords * 10.0):
        lines[i] = f"{lines[i][:30]}{x:8.3f}{y:8.3f}{z:8.3f}{lines[i][54:]}"
    return header + "\n".join(lines) + "\nTER\nEND\n"


def adjudicate(raw, out):
    controls = tests()
    assert digest(START) == CONFIG["start_sha256"]
    with np.load(raw / "samples.npz") as d:
        atoms, xyz = d["atoms_zero_based"], d["coords_nm"]
        assert xyz.shape == (4, 501, len(atoms), 3)
        assert np.array_equal(d["step"], np.arange(501) * 100)
        assert np.isfinite(d["energies_kj_mol"]).all()
        sites, angles = angles_for(atoms, xyz)
        assert np.allclose(angles, d["chi1_deg"], rtol=0, atol=1e-10)
        labels, candidates, evidence, targets = cohorts(angles, sites)
        reps = d["representatives_nm"]
        assert len(reps) == len(targets)
    out.mkdir(parents=True, exist_ok=True)
    (out / "representatives").mkdir(exist_ok=False)
    table(out / "controls.csv", controls)
    table(out / "sites.csv", labels)
    table(out / "candidates.csv", candidates)
    table(out / "evidence.csv", evidence)
    table(
        out / "targets.csv",
        targets,
        [
            "site",
            "state",
            "residue",
            "a_state",
            "references",
            "replica_ids",
            "example_replica",
            "example_frame",
            "example_ps",
            "window_start_ps",
            "chi1_deg",
            "pdb",
        ],
    )
    for rec, coords in zip(targets, reps, strict=True):
        ref = xyz[rec["example_replica"] - 1, rec["example_frame"]]
        assert np.array_equal(coords[atoms], ref)
        with (out / rec["pdb"]).open("x") as f:
            f.write(render_pdb(coords, rec))


def pack(source, out):
    """Keep exact angular coordinates, all C-alpha, energies, and full target snapshots."""
    assert digest(START) == CONFIG["start_sha256"]
    sites, ca = mapping(START)
    atoms = np.unique(np.r_[np.array([r[-1] for r in sites]).ravel(), ca])
    all_xyz, energy, costs = [], [], []
    keys = set()
    for spec in CONFIG["replicas"]:
        i = spec["id"]
        log = json.loads((source / f"rep{i}.json").read_text())
        assert int(log["cpu_threads"]) == 1 and log["saved"] == 501 and log["ps"] == 100.0
        assert all(
            log[f"{stem}_sha256"] == digest(HERE / f"{stem}.py")
            for stem in ("compare", "production")
        )
        assert log["protocol_sha256"] == digest(HERE / "protocol.json")
        keys.add(log["system_sha256"])
        path = source / f"rep{i}.npz"
        with np.load(path) as raw:
            assert all(spec[k] == log[k] == int(raw[k]) for k in spec)
            assert int(raw["steps"]) == 50000
            all_xyz.append(raw["positions_nm"])
            energy.append(raw["energies_kj_mol"])
        costs.append(dict(**log, raw_sha256=digest(path)))
    assert len(keys) == 1
    all_xyz = np.array(all_xyz)
    independent(all_xyz)
    assert all_xyz.shape == (4, 501, 582, 3)
    coords = all_xyz[:, :, atoms, :]
    _, angles = angles_for(atoms, coords)
    targets = cohorts(angles, sites)[-1]
    reps = np.array([all_xyz[r["example_replica"] - 1, r["example_frame"]] for r in targets])
    out.mkdir(parents=True, exist_ok=True)
    table(out / "costs.csv", costs)
    with (out / "samples.npz").open("xb") as f:
        np.savez_compressed(
            f,
            atoms_zero_based=atoms,
            coords_nm=coords,
            step=np.arange(501) * 100,
            chi1_deg=angles,
            energies_kj_mol=np.array(energy),
            representatives_nm=reps,
        )


if __name__ == "__main__":
    source, out = map(Path, sys.argv[1:])
    pack(source, out / DATA)
    adjudicate(out / DATA, out)
