"""Readable snapshots for manual review. Not labels, populations, or pathways."""

import sys
from pathlib import Path

import numpy as np
from evidence import START, read
from score import key
from search_atomic import angles, app, locate, save_csv, sha, unit, wells


def export(root, out):
    out.mkdir()
    lines = START.read_text().splitlines()
    assert all(x.startswith("ATOM") for x in lines[:582])
    ca, idx, sites, _ = locate(app.PDBFile(str(START)).topology)
    nominations = read(root / "predictions/nominations.csv")
    rows = []
    for q in read(root / "scores/handoff.csv"):
        if not q["trials"]:
            continue
        site, state = key(q)
        source = next(r for r in nominations if key(r) == key(q) and int(r["submitted"]))
        trial = source["trial"]
        center = int(source["center"])
        with np.load(root / "production" / trial / "trace.npz") as f:
            x = f["frames"][center, -1].astype(float)
        meta = [
            "REMARK 900 B3 V2 MODEL SNAPSHOT FOR REVIEW ONLY",
            f"REMARK 900 {trial} SEGMENT {center} SITE {site} CHI1 BIN {state}",
            "REMARK 900 NO EQUILIBRIUM OR KINETIC WEIGHT",
        ]
        for i, p in enumerate(x * 10):
            meta.append(lines[i][:30] + "".join(f"{v:8.3f}" for v in p) + lines[i][54:])
        meta.extend(lines[582:])
        path = out / f"site{site}_{state}.pdb"
        path.write_text("\n".join(meta) + "\n")
        reread = np.array(
            app.PDBFile(str(path)).getPositions(asNumpy=True).value_in_unit(unit.nanometer)
        )
        assert abs(x - reread).max() < 0.000051
        phi = angles(reread, idx)[list(sites).index(site)]
        assert int(wells(phi)) == state
        rows.append(
            dict(
                **q,
                source=trial,
                segment=center,
                chi1_deg=float(phi),
                file=path.name,
                sha256=sha(path),
                usage="review_only",
            )
        )
    save_csv(out / "index.csv", rows)


if __name__ == "__main__":
    export(*map(Path, sys.argv[1:]))
