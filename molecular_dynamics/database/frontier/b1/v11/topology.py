"""Check only the linked structure files. Concatenated short runs are ineligible."""

from pathlib import Path
import hashlib, json, sys, subprocess, shutil

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "v9"))
from archive import now, write

cache, out = map(Path, sys.argv[1:])
meta = json.loads((cache / "coarse").read_text())
version = meta["sha"]
manifest = [f["rfilename"] for f in meta["siblings"] if "/1kwgA03/" in f["rfilename"]]
write(out / "cg_files.csv", [dict(revision=version, file=x) for x in manifest])
rows = []
for f in manifest:
    if not f.endswith(".pdb"):
        continue
    hf = shutil.which("hf") or str(Path.home() / ".local/bin/hf")
    result = subprocess.run(
        [
            hf,
            "download",
            "abpark/transferable-cg",
            f,
            "--repo-type",
            "dataset",
            "--revision",
            version,
            "--local-dir",
            str(cache / "cg"),
        ],
        capture_output=True,
        timeout=150,
    )
    row = dict(time=now(), file=f, status=result.returncode, bytes="", sha256="", atom="", water="")
    if not result.returncode:
        raw = (cache / "cg" / f).read_bytes()
        lines = [l for l in raw.splitlines() if l.startswith((b"ATOM  ", b"HETATM"))]
        row.update(
            bytes=len(raw),
            sha256=hashlib.sha256(raw).hexdigest(),
            atom=len(lines),
            water=sum(l[17:20].strip() in (b"HOH", b"WAT", b"TIP", b"SOL") for l in lines),
        )
    rows.append(row)
write(out / "cg_topology.csv", rows)
