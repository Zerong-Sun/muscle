"""Rejudge frozen arrays with the original scorer. Handle an empty secondary CSV."""

import csv
import json
import shutil
import sys
import tempfile
from pathlib import Path

from blind import PROTOCOL, PACK, TRIAL, hashes, verify
from run import RESULT, build, score, sha


def replay(source, panel, methods, lock):
    with tempfile.TemporaryDirectory() as t:
        folder = Path(t)
        shutil.copyfile(source / "receipts.json", folder / "receipts.json")
        for m in methods:
            shutil.copytree(
                source / m,
                folder / m,
                ignore=shutil.ignore_patterns("scores", "diagnostic", "frontier.csv"),
            )
        score(panel, folder, methods, lock)
        for m in methods:
            for p in (folder / m).rglob("*"):
                if not p.is_file():
                    continue
                dest = source / p.relative_to(folder)
                if p.suffix == ".csv":
                    assert sha(p) == sha(dest), dest
            print(m, "verified all scoring and diagnostic CSVs")


if __name__ == "__main__":
    cfg = json.loads(PROTOCOL.read_text())
    assert hashes(cfg["primary"]) == cfg["files"]
    verify(cfg)
    assert sha(PACK / "seal.sha256") == cfg["exam"]
    replay(TRIAL, PACK, cfg["methods"], sha(PROTOCOL))
    for sub in sorted(RESULT.glob("*-*")):
        if not sub.is_dir() or not (sub / "receipts.json").exists():
            continue
        with tempfile.TemporaryDirectory() as tmp:
            panel = Path(tmp) / "regression"
            build(panel, sub.name.startswith("transfer-"))
            replay(sub, panel, [sub.name.split("-")[1]], sha(panel / "seal.sha256"))
