"""Rebuild the extra geometry and contact rows. This operation reads no hidden answers."""

import argparse
import csv
import hashlib
import json
import platform
import sys
import time
from datetime import datetime
from pathlib import Path

import h5py
import mdtraj as md
import numpy as np

BASE = Path(__file__).resolve().parent
V1 = BASE.parents[1] / "v1"
sys.path.insert(0, str(V1))
import features as f  # noqa: E402

DOMAIN = "1kwgA03"
TEMPS = (320, 348)


def stamp():
    return datetime.now().astimezone().isoformat()


def one(group, temp, rid, top, original, selected):
    begin, cpu = time.perf_counter(), time.process_time()
    raw = group[f"{temp}/{rid}/coords"]
    n = len(raw) - f.FRAMES
    f.require(0 < n < f.FRAMES and raw.shape[1:] == (top.n_atoms, 3), "unexpected count")
    last = raw[-f.FRAMES :]
    f.require(np.isfinite(last).all(), "nonfinite coordinates")
    x, ca = f.geometry(last, top, f.exposure(md.Trajectory(last / 10, top)))
    f.require(np.max(np.linalg.norm(np.diff(ca, axis=1), axis=-1)) < 4.5, "broken chain")
    x = np.rint(x * f.scales())
    f.require(np.isfinite(x).all() and abs(x).max() <= 32767, "out of range geometry")
    x = x.astype(np.int16)
    overlap = original["geometry"][rid, n:]
    delta = (x[:-n] / f.scales()) - overlap
    f.require(np.max(abs(delta[:, :-8])) == 0, "overlap differs outside exposure")
    i, j = selected - 1
    y = (np.linalg.norm(ca[:, i] - ca[:, j], axis=-1) < 8).astype(np.uint8)
    f.require(np.array_equal(y[:-n], original["contacts"][rid, n:]), "overlap contacts")
    # Compare a second SASA batch choice, without changing the original prefix.
    area = f.exposure(md.Trajectory(last[-n:] / 10, top))
    alt = np.rint(f.residue_mean(area.astype(float), f.segments(top.n_residues)) * 1000)
    f.require(np.isfinite(alt).all() and abs(alt).max() <= 32767, "tail SASA overflow")
    alt = alt.astype(np.int16)
    report = dict(
        temp_K=temp,
        replica=rid,
        stored=len(raw),
        overlap=len(delta),
        extra=n,
        overlap_contacts_mismatched=0,
        overlap_non_sasa_mismatched=0,
        overlap_sasa_diffs=int(np.count_nonzero(delta[:, -8:])),
        overlap_max_abs_sasa_nm2=round(float(abs(delta[:, -8:]).max()), 5),
        tail_max_abs_sasa_nm2=float(abs(alt - x[-n:, -8:]).max()) / 1000,
        wall_s=time.perf_counter() - begin,
        cpu_s=time.process_time() - cpu,
    )
    prefix = f"t{temp}_r{rid}_"
    return report, {prefix + "geometry": x[-n:], prefix + "contacts": y[-n:], prefix + "alt": alt}


def main(source, metadata, dest):
    started = stamp()
    begin, cpu = time.perf_counter(), time.process_time()
    meta = json.loads(metadata.read_text())
    matching = [r for r in meta["siblings"] if DOMAIN.lower() in r["rfilename"].lower()]
    f.require(len(matching) == 1, "ambiguous domain file")
    public = matching[0]
    keep = next(r for r in f.manifest() if r["domain"] == DOMAIN)
    f.require(public["lfs"]["sha256"] == keep["sha256"] == f.checksum(source), "invalid source")
    f.require(int(keep["bytes"]) == public["size"] == source.stat().st_size, "invalid size")
    dest.mkdir(parents=True, exist_ok=False)
    rows, arr = [], {}
    orig = {t: o for d, t, o in f.real() if d == DOMAIN and t in TEMPS}
    with np.load(f.SOURCE / "observations.npz") as data:
        _, pairs = f.contact_pairs(data, DOMAIN)
    with h5py.File(source) as h:
        g = h[DOMAIN]
        top = f.topology(g)
        inventory = {k: {r: len(g[k][r]["coords"]) for r in g[k]} for k in g if k.isdigit()}
        f.require(all(set(inventory[str(t)]) == set("01234") for t in TEMPS), "reassess replicas")
        for t in TEMPS:
            for r in (2, 3, 4):
                row, ext = one(g, t, r, top, orig[t], pairs)
                rows.append(row)
                arr.update(ext)
    np.savez_compressed(dest / "tails.npz", **arr)
    with (dest / "extraction.csv").open("w", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    manifest = dict(
        start=started,
        python=platform.python_version(),
        mdtraj=md.__version__,
        numpy=np.__version__,
        h5py=h5py.__version__,
        inventory=inventory,
        url="https://huggingface.co/api/datasets/compsciencelab/mdCATH?blobs=true",
        revision=meta["sha"],
        siblings=len(meta["siblings"]),
        matches=matching,
        metadata_sha256=hashlib.sha256(metadata.read_bytes()).hexdigest(),
        code=f.checksum(Path(__file__)),
        features_sha256=f.checksum(V1 / "features.py"),
        protocol=f.checksum(BASE / "PROTOCOL.md"),
        outputs={p.name: f.checksum(p) for p in sorted(dest.iterdir())},
        gpu_hours=0,
        wall_s=time.perf_counter() - begin,
        cpu_s=time.process_time() - cpu,
    )
    (dest / "source.json").write_text(json.dumps(manifest, indent=2) + "\n")
    print(len(rows), "held-out replicas", sum(r["extra"] for r in rows), "new observations")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for arg in ("source", "metadata", "output"):
        cli.add_argument(arg, type=Path)
    opts = cli.parse_args()
    main(opts.source, opts.metadata, opts.output)
