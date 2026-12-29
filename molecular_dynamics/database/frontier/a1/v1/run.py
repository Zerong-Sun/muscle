"""A1 release audit. The public verification mode never needs the panel key."""

import argparse
import csv
import json
import platform
import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory
from time import perf_counter, process_time

import numpy as np

from . import benchmark as b
from . import controls, scoring


def inputs():
    md = b.FRONTIER.parents[1]
    sources = [
        *(b.HERE / name for name in b.SCRIPTS),
        b.PATH_DATA,
        b.FRONTIER / "generation/metrics.py",
        b.FRONTIER / "a2/v1/sources.py",
        b.FRONTIER / "a2/v1/classification.csv",
        b.FRONTIER / "generation/villin_four_19001.pdb",
        md / "data/v1/warm.gro",
        md / "gpu/results/v1/system.json",
        *sorted((b.FRONTIER / "internal/data").glob("*.pdb")),
        *(b.FRONTIER / "sampling" / x for x in ("replay.py", "observations.npz", "source.csv")),
        *(
            md / f"gpu/results/v1/ns_stock_{seed}.{ext}"
            for seed in (101, 202)
            for ext in ("frames.npz", "csv")
        ),
    ]
    return {p.relative_to(b.ROOT).as_posix(): b.checksum(p.read_bytes()) for p in sources}


def baseline(out):
    """This deliberately weak submission is made from public inputs only."""
    with TemporaryDirectory() as tmp:
        path = Path(tmp) / "submission.json"
        script = Path(tmp) / "copy_start.py"
        script.write_bytes((b.HERE / script.name).read_bytes())
        submitted = subprocess.run(
            [sys.executable, "-I", str(script)],
            cwd=tmp,
            env={},
            input=(out / "public/split.json").read_bytes(),
            stdout=subprocess.PIPE,
            check=True,
        )
        path.write_bytes(submitted.stdout)
        return b.freeze(out, path, out / "copy_a.frozen.json", training_hashes=[])


def public_checks(out):
    if {p.name for p in (out / "public").iterdir()} != {"split.json", "template.json"}:
        raise ValueError("unexpected public files")
    split = json.loads((out / "public/split.json").read_bytes())
    if b.encode(b.template(split)) != (out / "public/template.json").read_bytes():
        raise ValueError("invalid blank template")
    if len({c["sequence"] for c in split["cases"]}) != 18:
        raise ValueError("sequence appears in both tasks or incomplete split")
    for case in split["cases"]:
        fields = {"id", "sequence", "a_nm", "target", "task"}
        if case["task"] == "discovery":
            fields.update({"residue_ids", "initial"})
        elif case["task"] == "path":
            fields.update({"b_nm", "length", "interval_ps"})
        else:
            raise ValueError("unknown task")
        if set(case) != fields:
            raise ValueError("unexpected fields in participant package")
    return split


def build(out, evidence, key):
    if out.exists():
        raise FileExistsError(out)
    start, cpu = perf_counter(), process_time()
    with TemporaryDirectory() as tmp:
        dev = Path(tmp)
        summary = controls.run(dev)
        if not summary["passed"] or not all(scoring.check_geometry().values()):
            raise ValueError("negative controls failed; do not lock")
        b.seal(out, evidence, key)
        public_checks(out)
        for file in dev.glob("*.csv"):
            b.save(out / file.name, file.read_bytes())
    receipt = baseline(out)
    checks = b.selftest(out, key)
    report = b.score(out, key, out / "copy_a.frozen.json", receipt)
    if report != b.score(out, key, out / "copy_a.frozen.json", receipt):
        raise ValueError("inconsistent scores")
    # Case identities, evidence and per-case discovery decisions remain reviewer-only.
    report.pop("rows")
    files = {
        p.relative_to(out).as_posix(): b.checksum(p.read_bytes())
        for p in out.rglob("*")
        if p.is_file()
    }
    audit = dict(
        controls=summary,
        checks=checks,
        copy_a=report,
        receipt=receipt,
        inputs=inputs(),
        files=files,
        numpy=np.__version__,
        python=platform.python_version(),
        wall_s=perf_counter() - start,
        cpu_s=process_time() - cpu,
    )
    b.save(out / "audit.json", (json.dumps(audit, indent=2, sort_keys=True) + "\n").encode())
    return summary


def verify(out, key=None):
    audit = json.loads((out / "audit.json").read_text())
    if inputs() != audit["inputs"]:
        raise ValueError("A1 input or code drift")
    for name, expected in audit["files"].items():
        if b.checksum((out / name).read_bytes()) != expected:
            raise ValueError(f"changed artifact: {name}")
    public_checks(out)
    with TemporaryDirectory() as tmp:
        if controls.run(Path(tmp)) != audit["controls"]:
            raise ValueError("regression failed")
        for file in Path(tmp).glob("*.csv"):
            with file.open() as a, (out / file.name).open() as ref:
                for new, old in zip(csv.reader(a), csv.reader(ref), strict=True):
                    for x, y in zip(new, old, strict=True):
                        if x != y and not np.isclose(float(x), float(y), rtol=1e-10, atol=1e-12):
                            raise ValueError(f"replication mismatch: {file.name}")
    if not all(scoring.check_geometry().values()):
        raise ValueError("geometry control failed")
    if key is not None:
        if b.selftest(out, key) != audit["checks"]:
            raise ValueError("reviewer self-test failed")
        result = b.score(out, key, out / "copy_a.frozen.json", audit["receipt"])
        result.pop("rows")
        if result != audit["copy_a"]:
            raise ValueError("rescoring differs")
    return dict(**audit["controls"], reviewer_verified=key is not None)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", type=Path)
    parser.add_argument("--evidence", type=Path, help="reviewer-only. Creates a NEW release")
    parser.add_argument("--key", type=Path)
    args = parser.parse_args()
    if args.evidence:
        if not args.key:
            parser.error("supply the location for a new reviewer key")
        print(build(args.run, args.evidence, args.key))
    else:
        print(verify(args.run, args.key))
