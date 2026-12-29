"""Download the four pinned mdCATH files into a separate cache and check each digest."""

import csv
import hashlib
import subprocess
import sys
from pathlib import Path


def verify(file, row):
    with file.open("rb") as f:
        if (
            file.stat().st_size != int(row["bytes"])
            or hashlib.file_digest(f, "sha256").hexdigest() != row["sha256"]
        ):
            raise ValueError(f"unexpected mdCATH content: {file}")


def fetch(cache):
    cache.mkdir(exist_ok=True, parents=True)
    with Path(__file__).with_name("external.csv").open() as fp:
        for row in csv.DictReader(fp):
            target = cache / (row["domain"] + ".h5")
            if not target.exists():
                partial = target.with_suffix(".partial")
                subprocess.run(
                    [
                        "curl",
                        "-fsSL",
                        "--retry",
                        "2",
                        "--continue-at",
                        "-",
                        "-o",
                        str(partial),
                        row["url"],
                    ],
                    check=True,
                )
                verify(partial, row)
                partial.rename(target)
            verify(target, row)
            print(row["domain"], target.stat().st_size, "OK", flush=True)


if __name__ == "__main__":
    fetch(Path(sys.argv[1]))
