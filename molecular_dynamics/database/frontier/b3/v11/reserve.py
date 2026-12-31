"""Custodian only. Keep reserve sources, answer and detailed selection records together."""

import io
import json
import os
import sys
import zipfile
from pathlib import Path

from catalog import HERE, digest
from cryptography.fernet import Fernet


def seal(root, private):
    private.mkdir(exist_ok=False, parents=True, mode=0o700)
    key = Fernet.generate_key()
    with (private / "reserve.key").open("xb") as f:
        f.write(key)
    data = io.BytesIO()
    with zipfile.ZipFile(data, "w", compression=zipfile.ZIP_DEFLATED) as z:
        for p in sorted(root.rglob("*")):
            if p.is_file() and "exam" not in p.relative_to(root).parts:
                z.write(p, str(p.relative_to(root)))
    with (HERE / "reserve.fernet").open("xb") as f:
        f.write(Fernet(key).encrypt(data.getvalue()))


def check(private, out):
    if out.exists():
        raise FileExistsError(out)
    data = Fernet((private / "reserve.key").read_bytes()).decrypt(
        (HERE / "reserve.fernet").read_bytes()
    )
    out.mkdir(parents=True, mode=0o700)
    with zipfile.ZipFile(io.BytesIO(data)) as z:
        for name in z.namelist():
            assert not Path(name).is_absolute() and ".." not in Path(name).parts
        z.extractall(out)
    folder = out / "reserve"
    p = folder / "seal.sha256"
    assert digest(p) == json.loads((HERE / "locks.json").read_text())["reserve"]
    for line in p.read_text().splitlines():
        h, k = line.split(maxsplit=1)
        assert digest(folder / k) == h
    assert len(list((folder / "public").glob("*.npy"))) == 2
    print("Verified sealed reserve, 2 cases. No scoring.")


if __name__ == "__main__":
    os.umask(0o077)
    if sys.argv[1] == "seal":
        seal(Path(sys.argv[2]), Path(sys.argv[3]))
    elif sys.argv[1] == "check":
        check(Path(sys.argv[2]), Path(sys.argv[3]))
