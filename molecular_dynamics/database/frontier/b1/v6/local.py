"""Inventory only possible new 1kwgA03 inputs, never copy paths or candidate contents."""

import os, sys, json, csv
from pathlib import Path
from collections import Counter
from datetime import datetime
import hashlib
from search import save


def scan(base):
    counts = Counter(
        manifests=0,
        matching_manifests=0,
        unparsed=0,
        matching_h5=0,
        reference_copies=0,
        other_trajectory_files=0,
        possible_restart=0,
    )
    old = "f2c684f338d97aa4568ce425e301fdef29186cffeb7c208c5b57e76c890b796d"
    for d, dirs, names in os.walk(base):
        dirs[:] = [
            k for k in dirs if k not in (".git", ".venv", "node_modules", "private", "__pycache__")
        ]
        for name in names:
            p = Path(d) / name
            if p.is_symlink():
                continue
            if name == "manifest.json":
                counts["manifests"] += 1
                try:
                    record = json.loads(p.read_bytes())
                except (OSError, ValueError):
                    counts["unparsed"] += 1
                else:
                    counts["matching_manifests"] += int("1kwga03" in json.dumps(record).lower())
            if "1kwga03" not in str(p.relative_to(base)).lower():
                continue
            ext = p.suffix.lower()
            if ext in (".h5", ".hdf5"):
                counts["matching_h5"] += 1
                with p.open("rb") as fp:
                    counts["reference_copies"] += int(
                        hashlib.file_digest(fp, "sha256").hexdigest() == old
                    )
            elif ext in (".xtc", ".trr", ".dcd", ".npz", ".nc"):
                counts["other_trajectory_files"] += 1
            elif ext in (".chk", ".cpt", ".coor", ".xsc", ".rst7", ".restart", ".vel"):
                counts["possible_restart"] += 1
    return dict(when=datetime.now().astimezone().isoformat(timespec="seconds"), **counts)


if __name__ == "__main__":
    save(Path(sys.argv[2]), [scan(Path(sys.argv[1]))])
