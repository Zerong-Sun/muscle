"""One-command, CPU-only verification of the frozen E1 release."""

import csv
import hashlib
import json
import subprocess
import sys

import numpy as np
from analyze import ARCH, HERE, MD, collect, save_or_check


def check_hashes(root, file):
    for line in file.read_text().splitlines():
        key, name = line.split(maxsplit=1)
        if hashlib.sha256((root / name).read_bytes()).hexdigest() != key:
            raise ValueError(f"file checksum mismatch: {name}")


def verify_refs(full_source):
    with np.load(ARCH / "reference.npz") as ref:
        if full_source:
            frontier = HERE.parents[1]
            check_hashes(frontier, HERE / "sources/internal.sha256")
            with np.load(frontier / "internal/results/conformations.npz") as original:
                for k in ref.files:
                    np.testing.assert_array_equal(original[k], ref[k])
        stock = MD / "gpu/results/v1"
        ca = json.loads((stock / "system.json").read_text())["ca"]
        np.testing.assert_array_equal(ref["villin_ca"], ca)
        for idx, seed in enumerate([101, 202]):
            with np.load(stock / f"ns_stock_{seed}.frames.npz") as f:
                xyz = f["x"].astype(float)
            with (stock / f"ns_stock_{seed}.csv").open() as f:
                hashes = {int(r["step"]): r["x"] for r in csv.DictReader(f)}
            for k, x in enumerate(xyz):
                assert hashlib.sha256(x.tobytes()).hexdigest() == hashes[25000 * k]
            np.testing.assert_array_equal(ref["villin_initial"], xyz[0, ca])
            np.testing.assert_array_equal(ref["villin_refs"][idx], xyz[1:, ca])


def main(full_source=False):
    if not __debug__:
        raise RuntimeError("Do not use -O for verification")
    check_hashes(HERE, HERE / "SHA256SUMS")
    check_hashes(HERE / "build", HERE / "build/sources.sha256")
    verify_refs(full_source)
    for script in ("prep/audit.py", "neighbor/verify.py", "kernel/audit.py"):
        args = [sys.executable, "-B", str(HERE / script)]
        if full_source and script.startswith("prep"):
            args.extend(["--source", str(HERE.parents[1] / "internal/results")])
        subprocess.run(args, check=True)
    tables = collect()
    save_or_check(tables, ARCH)
    print("E1 archive verified with no GPU access.")


if __name__ == "__main__":
    if sys.argv[1:] not in ([], ["--full-source"]):
        raise SystemExit("check.py [--full-source]")
    main(bool(sys.argv[1:]))
