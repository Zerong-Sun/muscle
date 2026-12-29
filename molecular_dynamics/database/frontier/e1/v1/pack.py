"""Make a portable, lossless archive of the E1 process ledgers and outputs."""

import json
import re
import sys
from hashlib import sha256
from pathlib import Path
from zipfile import ZIP_DEFLATED, ZipFile

import numpy as np


def pack(src, dest):
    dest.mkdir(parents=True)
    plan = json.loads((src / "plan.json").read_text())
    ledger = [json.loads(line) for line in (src / "process.jsonl").read_text().splitlines()]
    interrupted = plan["stage"] == "S02"
    assert [r["slot"] for r in ledger] == list(range(4 if interrupted else len(plan["jobs"])))
    assert [r["slot"] for r in ledger if r["rc"]] == ([3] if interrupted else [])
    seen = set()
    with ZipFile(dest / "raw.zip", "x", compression=ZIP_DEFLATED) as z:
        for file in ("load.jsonl", "process.jsonl", "plan.json"):
            z.write(src / file, file)
        if plan["stage"] == "S03":
            z.write(src / "freeze.jsonl", "freeze.jsonl")
            for row in map(json.loads, (src / "freeze.jsonl").read_text().splitlines()):
                file = src / (row["domain"] + ".npz")
                assert sha256(file.read_bytes()).hexdigest() == row["sha"]
                z.write(file, file.name)
        if plan["stage"] == "S06":
            for name, h in plan["inputs"].items():
                p = src / (name + ".npz")
                assert sha256(p.read_bytes()).hexdigest() == h
                z.write(p, p.name)
        for trial in ledger:
            key = f"{trial['slot']:03d}"
            directory = src / key
            log = (directory / "log.txt").read_text()
            log = re.sub(r'File "[^"]*/([^/"]+)"', r'File "\1"', log)
            z.writestr(key + "/log.txt", log)
            if trial["rc"]:
                assert "Writeback experiment does not support checkpoints" in log
                continue
            meta = json.loads((directory / "meta.json").read_text())
            z.write(directory / "meta.json", key + "/meta.json")
            files = [(directory / "constraints.npz", meta["domain"] + "-constraints.npz")]
            for row in meta["replicas"]:
                file = directory / f"{row['seed']}.npz"
                with np.load(file) as data:
                    assert sha256(data["xyz"].astype("<f8").tobytes()).hexdigest() == row["xyz_sha"]
                files.append((file, row["xyz_sha"] + ".npz"))
            for file, name in files:
                if name not in seen:
                    z.write(file, name)
                    seen.add(name)
                elif z.read(name) != file.read_bytes():
                    raise ValueError("inconsistent duplicate " + name)
            if meta["mode"] == "trace":
                for file in ("trace.csv", "ca.npz"):
                    z.write(directory / file, key + "/" + file)


if __name__ == "__main__":
    pack(Path(sys.argv[1]), Path(sys.argv[2]))
