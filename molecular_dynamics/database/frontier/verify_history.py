"""Audit archived runs against the code present when each output was frozen."""

import argparse
import hashlib
import json
import subprocess
from pathlib import Path
from tempfile import TemporaryDirectory

from d2.v2 import extract
from d2.v2.independent import paired
from round2 import TRACKS
from study import BASE, ROOT, digest, write

EARLY = "e105a74fdd6dfcda69bb9b1e56a7ed4e52fdcb26"
FINAL = "572cece9e341695c8810729ae2cc1e48e901488b"


def audit(folder):
    early_failure = folder.name == "r01" and folder.parents[3].name == "e4"
    revision = FINAL if folder.name == "r03" else EARLY
    lock = json.loads((folder / "freeze.json").read_text())
    for name, expected in lock["code"].items():
        if early_failure and name.endswith("/e4/v2/run.py"):
            name = (folder / "run-failed.py").relative_to(ROOT).as_posix()
        data = subprocess.check_output(["git", "show", revision + ":" + name], cwd=ROOT)
        assert hashlib.sha256(data).hexdigest() == expected, (folder, name)
    receipt = folder / "receipt.json"
    assert receipt.exists() != early_failure
    if early_failure:
        assert (folder / "error.log").stat().st_size
    for manifest in (
        [lock] if early_failure else [lock, json.loads(receipt.read_text())]
    ):
        for key, directory in [("inputs", ROOT), ("files", folder)]:
            for name, expected in manifest[key].items():
                assert digest(directory / name) == expected, (folder, name)
    print(folder.relative_to(BASE), "recorded failure" if early_failure else "scored")


def audit_b3():
    with TemporaryDirectory() as tmp:
        for src, target in [
            (extract, BASE / "d2/v2/rounds.csv"),
            (paired, BASE / "d2/v2/independent/nominations.csv"),
        ]:
            copy = Path(tmp) / target.name
            write(copy, src.extract())
            assert copy.read_bytes() == target.read_bytes(), target
        print("B3 historical rows matched", extract.SHA)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--b3", action="store_true", help="Also check the B3 Git snapshot."
    )
    args = parser.parse_args()
    assert __debug__, "Use Python without -O."
    for track in TRACKS:
        for tag in ["r01", "r03"] + (["r02"] if track == "e4" else []):
            audit(BASE / track / "v2/results/2026-12-30" / tag)
    if args.b3:
        audit_b3()
