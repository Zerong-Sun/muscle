"""Read-only reconstruction of paired CSVs, freeze checks and stress windows."""

import json
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np
from contrast import V2
from contrast import main as compare
from readback import read
from search import digest
from stage import main as stage

ROOT = V2 / "results/2026-12-29"


def verify_pair(work):
    runs = ["dev-local", "hold-base", "hold-local"]
    receipts = {}
    for name in runs:
        archived = ROOT / name
        temp = work / name
        temp.mkdir()
        for f in ("freeze.json", "costs.csv", "rounds.csv", "segments.csv", "predictions"):
            (temp / f).symlink_to(archived / f)
        receipts[name] = digest(temp / "freeze.json")
    for name in runs:
        archived = ROOT / name
        temp = work / name
        split, gate = name.split("-")
        peer = [] if split == "dev" else [receipts["hold-local" if gate == "base" else "hold-base"]]
        saved = json.loads((archived / "scores/audit.json").read_text())
        assert saved["receipt"] == receipts[name]
        stage("score", split, gate, temp, saved["receipt"], saved["seal"], *peer)
        for f in (archived / "scores").glob("*.csv"):
            assert digest(f) == saved["tables"][f.name] == digest(temp / "scores" / f.name), f
        costs = read(temp / "costs.csv")
        assert len(costs) == (150 if split == "dev" else 300)
        assert all(int(r["steps"]) == 5120 and float(r["cpu_s"]) > 0 for r in costs)
        print(name, len(costs), "re-scored")
    compare(ROOT, work / "comparison")
    for f in (ROOT / "contrast").glob("*.csv"):
        assert digest(f) == digest(work / "comparison" / f.name)
    s = ROOT / "stress"
    lock = json.loads((s / "freeze.json").read_text())
    assert lock["code"] == digest(V2 / "stress.py")
    for name, sha in lock["files"].items():
        assert sha == digest(s / name)
    assert digest(s / "windows.csv") == digest(ROOT / "stress-test/windows.csv")
    assert digest(s / "traces.npz") == digest(ROOT / "stress-test/traces.npz")
    with np.load(s / "traces.npz") as data:
        assert len(data.files) == 40
        for row in read(s / "costs.csv"):
            assert data[row["seed"]].shape[0] == 100
    print("40 post-hoc challenges, 3,200 steps each, both runs identical")


def main():
    with tempfile.TemporaryDirectory() as td:
        verify_pair(Path(td))
    for script in [
        "heldout/check.py",
        "overlap/check.py",
        "upstream/checks.py",
        "upstream/replay.py",
    ]:
        p = V2 / script
        subprocess.run([sys.executable, "-B", p.name], cwd=p.parent, check=True)
    print("B3 paired search and public input checks passed")


if __name__ == "__main__":
    main()
