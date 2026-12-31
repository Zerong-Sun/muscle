"""Verify potential B1 inputs without treating a repository name as a new replica."""

import csv
import hashlib
import json
import sys
import time
from pathlib import Path

import h5py
import numpy as np
from scipy.spatial import cKDTree

HERE = Path(__file__).resolve().parent
TEMPLATE = json.loads((HERE.parent / "v2/intake/manifest.template.json").read_text())


def write(p, rows):
    with p.open("x", newline="") as stream:
        w = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def stores(directory, out):
    rows = []
    for name in (
        "compsciencelab",
        "Camille1054",
        "qyp111",
        "jiangzhongxu",
        "Xu-AI4Science",
        "MannnBeo",
    ):
        d = json.loads((directory / (name + ".json")).read_text())
        hits = [r for r in d["siblings"] if "1kwga03" in r["rfilename"].lower()]
        assert len(hits) <= 1
        hit = hits[0] if hits else {}
        sha = hit.get("lfs", {}).get("sha256", "")
        status = "no_domain_file"
        if sha == TEMPLATE["reference_sha256"]:
            status = "old_reference" if name == "compsciencelab" else "same_bytes"
        elif hits:
            status = "unverified_other_format"
        rows.append(
            dict(
                repository=d["id"],
                revision=d["sha"],
                files=len(d["siblings"]),
                file=hit.get("rfilename", ""),
                size=hit.get("size", ""),
                sha256=sha,
                status=status,
                url="https://huggingface.co/datasets/" + d["id"] + "/tree/" + d["sha"],
            )
        )
    write(out / "repositories.csv", rows)


def review(path, out):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1 << 20), b""):
            digest.update(block)
    assert digest.hexdigest() == TEMPLATE["reference_sha256"]
    with h5py.File(path) as f:
        g = f["1kwgA03"]
        assert (
            hashlib.sha256(g["pdbProteinAtoms"][()]).hexdigest()
            == TEMPLATE["pdbProteinAtoms_sha256"]
        )
        pdb = g["pdb"][()].decode().splitlines()
        water = np.array(
            [
                [float(line[i : i + 8]) for i in (30, 38, 46)]
                for line in pdb
                if line.startswith("ATOM") and line[12:16].strip() == "OH2"
            ]
        )
        assert len(water) == 3534
        inventory = []
        for t in ("320", "348", "379", "413", "450"):
            for rid in sorted(g[t]):
                q = g[t][rid]
                box = q["box"][:]
                assert np.array_equal(box, np.diag(np.diag(box))) and q["coords"].shape[1:] == (
                    799,
                    3,
                )
                inventory.append(
                    dict(
                        K=t,
                        replica=rid,
                        frames=q["coords"].shape[0],
                        atoms=799,
                        box_nm=" ".join(str(x) for x in box.diagonal()),
                        prior=True,
                        accepted_new=False,
                    )
                )
        write(out / "inventory.csv", inventory)
        rows = []
        for t in ("320", "348"):
            for rid in sorted(g[t]):
                box = np.diag(g[t + "/" + rid + "/box"][:]).astype(float) * 10
                # Recheck all periodic pairs with a separate minimum-image implementation.
                tree = cKDTree(water % box, boxsize=box)
                pairs = tree.query_pairs(2.0)
                minimum = np.inf
                count = 0
                for i in range(0, len(water), 100):
                    delta = water[i : i + 100, None, :] - water
                    delta -= box * np.rint(delta / box)
                    d2 = np.einsum("...i,...i->...", delta, delta)
                    d2[np.arange(len(d2)), i + np.arange(len(d2))] = np.inf
                    minimum = min(minimum, d2.min())
                    count += int((d2 < 4).sum())
                assert count == 2 * len(pairs)
                rows.append(
                    dict(
                        K=t,
                        replica=rid,
                        waters=len(water),
                        non_periodic_lt2A=len(cKDTree(water).query_pairs(2.0)),
                        periodic_lt2A=len(pairs),
                        min_A=float(np.sqrt(minimum)),
                        unverified_restart=True,
                    )
                )
        write(out / "restart.csv", rows)
        meta = dict(
            sha256=digest.hexdigest(),
            keys=list(g),
            production_keys=list(g["320/0"]),
            atoms=sum(line.startswith("ATOM") for line in pdb),
            saved_frames=sum(r["frames"] for r in inventory),
            embedded={
                k: hashlib.sha256(g[k][()]).hexdigest() for k in ("pdb", "psf", "pdbProteinAtoms")
            },
        )
        (out / "structure.json").write_text(json.dumps(meta, indent=2) + "\n")


if __name__ == "__main__":
    start = time.perf_counter()
    out = Path(sys.argv[2])
    out.mkdir()
    review(Path(sys.argv[1]), out)
    if len(sys.argv) > 3:
        stores(Path(sys.argv[3]), out)
    print("wall_s", time.perf_counter() - start, "cpu_s", time.process_time())
