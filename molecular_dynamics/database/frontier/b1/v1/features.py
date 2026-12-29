"""Offline B1 features. h5py and MDTraj are needed only to rebuild the archive."""

from __future__ import annotations

import csv
import time
from hashlib import sha256
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parents[1] / "sampling"
TEMPS = (320, 348, 379, 413, 450)
FRAMES = 400
SEGMENTS = 8
SPHERE_POINTS = 96


def manifest():
    with (SOURCE / "source.csv").open() as f:
        return list(csv.DictReader(f))


def checksum(path):
    h = sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def require(condition, msg):
    if not condition:
        raise ValueError(msg)


def topology(data):
    import mdtraj as md

    lines = [
        line
        for line in data["pdbProteinAtoms"][()].decode().splitlines()
        if line.startswith(("ATOM", "HETATM"))
    ]
    total = int(data.attrs["numProteinAtoms"])
    require(len(lines) == total and data.attrs["numChains"] == 1, "atom count or chains")
    top = md.Topology()
    chain = top.add_chain()
    previous = None
    for line, resid, element, resname in zip(
        lines, data["resid"][:], data["element"][:], data["resname"][:], strict=True
    ):
        if previous != resid:
            residue = top.add_residue(resname.decode(), chain)
            previous = resid
        top.add_atom(line[12:16].strip(), md.element.get_by_symbol(element.decode()), residue)
    require(top.n_atoms == total and top.n_residues == data.attrs["numResidues"], "topology")
    return top


def exposure(traj):
    import mdtraj as md

    area = md.shrake_rupley(traj, mode="residue", probe_radius=0.14, n_sphere_points=SPHERE_POINTS)
    require(np.isfinite(area).all() and area.min() >= 0, "SASA")
    return area


def exposure_cache(row, source, output):
    """Cache the expensive per-residue areas separately from cheap features."""
    import h5py
    import mdtraj as md

    domain = row["domain"]
    path = source / (domain + ".h5")
    wall, cpu = time.perf_counter(), time.process_time()
    require(path.stat().st_size == int(row["bytes"]) and checksum(path) == row["sha256"], domain)
    with h5py.File(path, "r") as h:
        data = h[domain]
        top = topology(data)
        area = np.empty((len(TEMPS), 5, FRAMES, top.n_residues), np.float32)
        for t, temp in enumerate(TEMPS):
            for r in range(5):
                coords = data[f"{temp}/{r}/coords"][:FRAMES]
                require(
                    coords.shape == (FRAMES, top.n_atoms, 3) and np.isfinite(coords).all(),
                    f"{domain} {temp} {r}",
                )
                area[t, r] = exposure(md.Trajectory(coords / 10, top))
            print(domain, temp, "K SASA complete", flush=True)
    np.savez(
        output / (domain + ".npz"),
        area=area,
        source=row["sha256"],
        points=SPHERE_POINTS,
        wall_s=time.perf_counter() - wall,
        cpu_s=time.process_time() - cpu,
    )


def segments(n):
    return np.array_split(np.arange(n), SEGMENTS)


def geometry_names(n):
    labels = [f"{g[0] + 1}-{g[-1] + 1}" for g in segments(n)]
    pairs = [f"{labels[i]}_{labels[j]}" for i, j in zip(*np.triu_indices(SEGMENTS, 1), strict=True)]
    return (
        [f"ca_center_nm_{p}" for p in pairs]
        + [f"axis_cos_{p}" for p in pairs]
        + [
            f"{s}_{label}"
            for s in ("phi_sin", "phi_cos", "psi_sin", "psi_cos", "sasa_nm2")
            for label in labels
        ]
    )


def contact_pairs(obs, domain):
    keep = obs[domain + "_r"] < 9.5  # ref Å, not a statistic fit to observed trajectories
    return keep, obs[domain + "_ij"][:, keep]


def names(domain, key):
    with np.load(SOURCE / "observations.npz") as obs:
        if key == "geometry":
            return geometry_names(int(obs[domain + "_ij"].max()))
        if key == "contacts":
            _, pairs = contact_pairs(obs, domain)
            return [f"ca_lt_0.8nm_{i}_{j}" for i, j in pairs.T]
    raise KeyError(key)


def scales():
    n = SEGMENTS * (SEGMENTS - 1) // 2
    return np.repeat([1000, 10000, 1000], [n, n + 4 * SEGMENTS, SEGMENTS])


def real():
    """Yield in the order in source.csv, then increasing K. Keep replicas separate."""
    inputs = HERE / "inputs"
    with (inputs / "audit.csv").open() as f:
        audit = {x["domain"]: x for x in csv.DictReader(f)}
    obsfile = SOURCE / "observations.npz"
    digest = checksum(obsfile)
    with np.load(obsfile) as obs:
        for row in manifest():
            domain = row["domain"]
            item = audit[domain]
            file = inputs / (domain + ".npz")
            require(
                item["source_sha256"] == row["sha256"]
                and item["contacts_sha256"] == digest
                and item["archive_sha256"] == checksum(file),
                f"{domain}: unexpected input hash",
            )
            with np.load(file) as archive:
                require(
                    tuple(archive["temperatures"]) == TEMPS
                    and tuple(archive["replicas"]) == tuple(range(5))
                    and tuple(archive["frames"]) == tuple(range(FRAMES)),
                    "frame indexing",
                )
                raw = archive["geometry"]
                require(
                    raw.shape == (len(TEMPS), 5, FRAMES, len(scales())) and raw.dtype == np.int16,
                    f"{domain}: geometry shape/type",
                )
            keep, _ = contact_pairs(obs, domain)
            bits = obs[domain + "_bits"]
            require(bits.shape[:3] == raw.shape[:3], f"{domain}: contacts shape")
            for t, temp in enumerate(TEMPS):
                c = np.unpackbits(bits[t], count=len(keep), axis=-1)[..., keep]
                yield domain, temp, {"geometry": raw[t] / scales(), "contacts": c.astype(float)}


def residue_mean(x, groups):
    return np.stack([x[:, g].mean(1) for g in groups], axis=1)


def geometry(coords, top, area):
    """Coordinates in Å and area in nm², residue order follows pdbProteinAtoms."""
    import mdtraj as md

    indices = np.array([[r.atom(a).index for a in ("N", "CA", "C")] for r in top.residues])
    n, ca, c = indices.T
    xyz = coords.astype(float)[:, ca]
    groups = segments(top.n_residues)
    d = residue_mean(xyz, groups)
    v = np.stack([xyz[:, g[-2:]].mean(1) - xyz[:, g[:2]].mean(1) for g in groups], axis=1)
    norms = np.linalg.norm(v, axis=-1, keepdims=True)
    require(norms.min() > 1e-6, "axis undefined")
    v /= norms
    i, j = np.triu_indices(SEGMENTS, 1)
    matrix = [np.linalg.norm(d[:, i] - d[:, j], axis=-1) / 10, (v[:, i] * v[:, j]).sum(-1)]
    traj = md.Trajectory(coords / 10, top)
    phi = np.column_stack([c[:-1], n[1:], ca[1:], c[1:]])
    psi = np.column_stack([n[:-1], ca[:-1], c[:-1], n[1:]])
    for atoms, pos in ((phi, np.arange(1, len(ca))), (psi, np.arange(len(ca) - 1))):
        torsions = md.compute_dihedrals(traj, atoms, periodic=False).astype(float)
        selected = [np.flatnonzero(np.isin(pos, g)) for g in groups]
        matrix.extend([residue_mean(func(torsions), selected) for func in (np.sin, np.cos)])
    matrix.append(residue_mean(area.astype(float), groups))
    return np.hstack(matrix), xyz


def rebuild_one(row, source, areas, output, obs, digest):
    import h5py

    domain = row["domain"]
    path = source / (domain + ".h5")
    wall, cpu = time.perf_counter(), time.process_time()
    require(path.stat().st_size == int(row["bytes"]) and checksum(path) == row["sha256"], domain)
    with np.load(areas / (domain + ".npz")) as cache:
        require(
            cache["source"] == row["sha256"] and cache["points"] == SPHERE_POINTS, "SASA metadata"
        )
        areas_by_residue = cache["area"]
        area_wall = float(cache["wall_s"])
        area_cpu = float(cache["cpu_s"])
    archive = output / (domain + ".npz")
    values = np.zeros((len(TEMPS), 5, FRAMES, len(scales())), dtype=np.int16)
    with h5py.File(path, "r") as h:
        data = h[domain]
        top = topology(data)
        n = top.n_residues
        require(areas_by_residue.shape == (len(TEMPS), 5, FRAMES, n), "exposure shape")
        i, j = np.triu_indices(n, k=4)
        require(np.array_equal(obs[domain + "_ij"], np.stack([i, j]) + 1), "pair mismatch")
        bits = obs[domain + "_bits"]
        lengths = []
        for t, temp in enumerate(TEMPS):
            for r in range(5):
                xyz = data[f"{temp}/{r}/coords"]
                lengths.append(xyz.shape[0])
                require(xyz.shape[0] >= FRAMES and xyz.shape[1:] == (top.n_atoms, 3), "coordinates")
                x, ca = geometry(xyz[:FRAMES], top, areas_by_residue[t, r])
                require(np.max(np.linalg.norm(np.diff(ca, axis=1), axis=-1)) < 4.5, "broken chain")
                expected = np.packbits(np.linalg.norm(ca[:, i] - ca[:, j], axis=-1) < 8, axis=-1)
                require(
                    np.array_equal(bits[t, r], expected), f"contact mismatch {domain} {temp} {r}"
                )
                q = np.rint(x * scales())
                require(np.isfinite(q).all() and np.abs(q).max() <= 32767, "invalid feature value")
                values[t, r] = q.astype(np.int16)
    np.savez_compressed(
        archive,
        geometry=values,
        temperatures=TEMPS,
        replicas=np.arange(5),
        frames=np.arange(FRAMES),
    )
    return dict(
        domain=domain,
        source_sha256=row["sha256"],
        contacts_sha256=digest,
        archive_sha256=checksum(archive),
        archive_bytes=archive.stat().st_size,
        residues=n,
        source_frames_min=min(lengths),
        source_frames_max=max(lengths),
        checked_frames=values.shape[0] * values.shape[1] * values.shape[2],
        checked_pairs_per_frame=len(i),
        contact_features=int(contact_pairs(obs, domain)[0].sum()),
        geometry_features=len(scales()),
        mismatches=0,
        sasa_wall_s=round(area_wall, 4),
        sasa_cpu_s=round(area_cpu, 4),
        extract_wall_s=round(time.perf_counter() - wall, 4),
        extract_cpu_s=round(time.process_time() - cpu, 4),
    )


def rebuild(source, output, areas):
    output.mkdir(exist_ok=True, parents=True)
    obsfile = SOURCE / "observations.npz"
    digest = checksum(obsfile)
    with np.load(obsfile) as obs, (output / "audit.csv").open("x", newline="") as f:
        for idx, row in enumerate(manifest()):
            stats = rebuild_one(row, source, areas, output, obs, digest)
            if not idx:
                writer = csv.DictWriter(f, fieldnames=list(stats))
                writer.writeheader()
            writer.writerow(stats)
            f.flush()
            print(row["domain"], stats["checked_frames"], "frames checked", flush=True)


if __name__ == "__main__":
    from argparse import ArgumentParser
    from tempfile import TemporaryDirectory

    cli = ArgumentParser(description=__doc__)
    cli.add_argument("source", type=Path, help="directory containing <domain>.h5")
    cli.add_argument("output", type=Path, help="fresh directory to contain geometry and audit")
    args = cli.parse_args()
    if args.output.exists():
        cli.error("choose a fresh directory to preserve the original archive")
    with TemporaryDirectory() as scratch:
        for item in manifest():
            exposure_cache(item, args.source, Path(scratch))
        rebuild(args.source, args.output, Path(scratch))
