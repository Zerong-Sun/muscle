"""Record MDposit provenance and compare the public default trajectory with the locked original."""

from pathlib import Path
import json, sys
import h5py
import mdtraj as md
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "v9"))
from directories import look, write

cache, out = map(Path, sys.argv[1:])
base = "https://mdposit.mddbr.eu/api/rest/v2/projects/"


def load(k):
    return json.loads((cache / k).read_text())


pdb = {r["id"] for r in load("pointers-pdbs")}
assert (
    pdb
    == {r["id"] for r in load("pointers-proteins")}
    == {r["id"] for r in load("pointers-pdbs-lower")}
)
(which,) = load("pointers-chains")
id_ = which["id"]
assert id_ in pdb
urls = [(k, base + k) for k in sorted(pdb)] + [
    ("rawtrue", base + id_ + "?raw=true"),
    ("trajectoryformatxtc", base + id_ + "/trajectory?format=xtc"),
    ("structure", base + id_ + "/structure"),
]
rows = [look(cache, k, v) for k, v in urls]
write(out / "retrieval.csv", rows)
assert all(r["status"] == "200" for r in rows)
write(
    out / "projects.csv",
    [
        dict(
            id=k,
            exact_chain=k == id_,
            name=load(k)["metadata"]["NAME"],
            runs=load(k)["mdcount"],
            frames=load(k)["totalFrames"],
            updated=load(k)["updateDate"],
        )
        for k in sorted(pdb)
    ],
)
d = load("rawtrue")
assert d["metadata"]["NAME"] == "mdCATH 1kwgA03" and d["accession"] == id_
write(
    out / "record.csv",
    [
        dict(field=k, value=d["metadata"][k])
        for k in "NAME PROGRAM FRAMESTEP TIMESTEP TEMP ENSEMBLE FF WAT SYSTATS SOLVATS SOLVRES CITATION".split()
    ],
)
files = {}
for r in d["mds"]:
    for f in r["files"]:
        files[f["name"]] = files.get(f["name"], 0) + 1
write(out / "file_types.csv", [dict(file=k, runs=v) for k, v in sorted(files.items())])
with md.formats.XTCTrajectoryFile(str(cache / "trajectoryformatxtc")) as fp:
    x = fp.read()[0].astype(float)
with h5py.File(cache / "compsciencelab/data/mdcath_dataset_1kwgA03.h5") as data:
    domain = data["1kwgA03"]
    paired = []
    fits = []
    for r in d["mds"]:
        t, rep = r["name"].split("_rep")
        target = domain[t][str(int(rep) - 1)]["coords"]
        assert target.shape == (r["frames"], r["atoms"], 3) and int(t) == int(r["metadata"]["TEMP"])
        paired.append(
            dict(
                name=r["name"],
                mdcath=target.name,
                frames=r["frames"],
                atoms=r["atoms"],
                time=r["time"],
                default=r == d["mds"][d["mdref"]],
            )
        )
        if t not in ("320", "348"):
            continue
        y = target[:].astype(float) * 0.1
        n = min(len(x), len(y))
        a = x[:n] - x[:n].mean(1, keepdims=True)
        b = y[:n] - y[:n].mean(1, keepdims=True)
        u, _, vt = np.linalg.svd(a.transpose(0, 2, 1) @ b)
        u[:, :, -1] *= np.sign(np.linalg.det(u @ vt))[:, None]
        rmsd = np.sqrt((((a @ u @ vt) - b) ** 2).sum(-1).mean(1))
        fits.append(
            dict(
                reference=r["name"],
                xtc=d["mds"][d["mdref"]]["name"],
                frames=n,
                min_nm=rmsd.min(),
                median_nm=np.median(rmsd),
                max_nm=rmsd.max(),
            )
        )
    assert len(paired) == 25 and sum(r["frames"] for r in paired) == 11140
    write(out / "mapped.csv", paired)
    write(out / "default_xtc.csv", fits)
