"""Verify Hub metadata, test direct file access, and separate denied or missing data."""

import hashlib
import json
import shutil
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "v9"))
from archive import now, write


def inspect(r):
    repo, path = r
    base = "https://huggingface.co/datasets/" + repo
    obj = dict(
        time=now(),
        repo=repo,
        file=path,
        url=base + "/resolve/main/" + path,
        revision="",
        gated="",
        status="",
        bytes="",
        sha256="",
        detail="",
    )
    cmd = shutil.which("hf") or str(Path.home() / ".local/bin/hf")

    def hf(*args):
        return subprocess.run([cmd, *args], capture_output=True, text=True, timeout=200)

    meta = hf("datasets", "info", repo, "--format", "json")
    if meta.returncode == 0:
        doc = json.loads(meta.stdout)
        obj.update(revision=doc.get("sha"), gated=doc.get("gated"))
    d = root / repo.split("/")[0]
    res = hf(
        "download",
        repo,
        path,
        "--type",
        "dataset",
        "--revision",
        obj["revision"] or "main",
        "--local-dir",
        str(d),
    )
    if res.returncode == 0:
        data = (d / path).read_bytes()
        obj.update(status="downloaded", bytes=len(data), sha256=hashlib.sha256(data).hexdigest())
    else:
        import re

        obj.update(
            status="failed",
            detail=" ".join(
                sorted(
                    set(
                        re.findall(
                            r"approval|Access denied|401|403|429|GatedRepoError|not in the authorized list|Access to dataset|restricted|timed out|Connection error",
                            res.stderr,
                        )
                    )
                )
            ),
        )
    return obj


if __name__ == "__main__":
    root, out = map(Path, sys.argv[1:])
    write(
        out / "hub.csv",
        [
            inspect(r)
            for r in [
                ("Xu-AI4Science/mdcath-backbone", "1kwgA03.npz"),
                ("compsciencelab/mdCATH", "data/mdcath_dataset_1kwgA03.h5"),
            ]
        ],
    )
