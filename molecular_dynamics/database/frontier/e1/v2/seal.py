"""Pack original trials. Deduplicate only byte-identical coordinate files."""

import json
import sys
from pathlib import Path
from zipfile import ZIP_DEFLATED, ZipFile

from batch import NAMES, digest, jobs
from x05 import CFG as X05

import pack as legacy

FORMAL = ("X01", "N02", "F01", "K02", "K03", "K04", "Y02", "X02", "X03", "X04", "X05", "R01")
PHYSICS = ("L01", "L02")
PRODUCTION = ("F01", "R01", "X01", "X02", "X03", "X04", "X05")


def pack(src, root):
    stage = src.name
    dest = root / stage
    if stage == "K04":
        dest.mkdir(parents=True)
        with ZipFile(dest / "raw.zip", "x", compression=ZIP_DEFLATED) as z:
            files = ["load.jsonl", "plan.json", "process.jsonl"]
            files += [
                f"{i:03d}/{f}"
                for i in range(4)
                for f in ("record.json", "ca.npz", "log.txt", "trace.csv")
            ]
            for file in files:
                z.write(src / file, file)
        return
    if stage == "K03":
        dest.mkdir(parents=True)
        with ZipFile(dest / "raw.zip", "x", compression=ZIP_DEFLATED) as z:
            files = ["load.jsonl", "plan.json", "process.jsonl"]
            files += [
                f"{i:03d}/{f}" for i in range(8) for f in ("record.json", "ca.npz", "log.txt")
            ]
            for file in files:
                z.write(src / file, file)
        return
    if stage in ("X01", *PHYSICS):
        legacy.pack(src, dest)
        if stage in PHYSICS:
            with ZipFile(dest / "raw.zip", "a", compression=ZIP_DEFLATED) as z:
                z.write(src / "extension.json", "extension.json")
        return
    plan = json.loads((src / "plan.json").read_text())
    assert stage == plan["stage"] and plan["jobs"] == list(jobs(stage))
    ledger = [json.loads(r) for r in (src / "process.jsonl").read_text().splitlines()]
    assert len(ledger) == len(plan["jobs"])
    dest.mkdir(parents=True)
    with ZipFile(dest / "raw.zip", "x", compression=ZIP_DEFLATED) as z:
        seen = {}

        def add(file, name):
            h = digest(file)
            if name in seen:
                assert h == seen[name]
            else:
                seen[name] = h
                z.write(file, name)

        for f in ("plan.json", "process.jsonl", "load.jsonl"):
            add(src / f, f)
        if stage == "X05":
            assert json.loads((src / "extension.json").read_text())["config"] == X05
            add(src / "extension.json", "extension.json")
        for name in NAMES if stage == "F01" else ():
            add(src / (name + ".npz"), name + ".npz")
        for i, (job, row) in enumerate(zip(plan["jobs"], ledger, strict=True)):
            assert row["slot"] == i and not row["rc"]
            folder = src / f"{i:03d}"
            add(folder / "log.txt", folder.name + "/log.txt")
            if stage == "F01":
                continue
            add(folder / "meta.json", folder.name + "/meta.json")
            meta = json.loads((folder / "meta.json").read_text())
            assert [[r["domain"], r["seed"]] for r in meta["replicas"]] == job["tasks"]
            for domain in job["group"]:
                f = domain + "-constraints.npz"
                add(folder / f, f)
            for r in meta["replicas"]:
                add(folder / f"{r['seed']}.npz", r["xyz_sha"] + ".npz")
                add(folder / f"{r['seed']}.contacts.npy", r["contacts_sha"] + ".contacts.npy")


if __name__ == "__main__":
    source, root = [Path(p).resolve() for p in sys.argv[1:3]]
    for stage in sys.argv[3:] or (*PRODUCTION, *PHYSICS, "K03", "K04"):
        if stage == "exclusive":
            dest = root / stage
            dest.mkdir(parents=True, exist_ok=True)
            for k in FORMAL:
                file = k + ".jsonl"
                saved = source / stage / file
                if k == "N02" and (source / stage / "N02b.jsonl").exists():
                    (dest / "N02a.jsonl").write_bytes(saved.read_bytes())
                    saved = source / stage / "N02b.jsonl"
                target = dest / file
                if target.exists():
                    assert target.read_bytes() == saved.read_bytes()
                else:
                    target.write_bytes(saved.read_bytes())
        else:
            pack(source / stage, root)
