"""Read Zenodo ZIP central directories and public TSV manifests, never extract files."""

import csv
import io
import json
from pathlib import Path
import sys
import zipfile

import requests


def inspect(item, entry):
    name, length = entry["key"], entry["size"]
    url = entry["links"]["self"]
    result = dict(
        record=item["id"],
        file=name,
        bytes=length,
        status="",
        entries="",
        domain_hits="",
        pdb_hits="",
        names="",
        url=url,
    )
    try:
        start = max(0, length - 4194304)
        with requests.get(
            url, headers={"Range": f"bytes={start}-{length-1}"}, stream=True, timeout=25
        ) as response:
            result["status"] = response.status_code
            if response.status_code != 206 and (start or response.status_code != 200):
                return result
            data = response.raw.read(4194305)
            if len(data) != length - start:
                result["status"] = "unexpected_length"
                return result
        if name.endswith(".zip"):
            with zipfile.ZipFile(io.BytesIO(data)) as archive:
                names = archive.namelist()
        else:
            assert not start
            names = data.decode().splitlines()
        result["entries"] = len(names)
        matches = [s for s in names if "1kwg" in s.lower()]
        result["domain_hits"] = sum("1kwga03" in s.lower() for s in matches)
        result["pdb_hits"] = len(matches)
        result["names"] = " ".join(matches[:3])[:350]
    except (ValueError, OSError, zipfile.BadZipFile) as exc:
        result["status"] = type(exc).__name__
    return result


if __name__ == "__main__":
    records = json.loads(Path(sys.argv[1]).read_text())["hits"]["hits"]
    with open(sys.argv[2], "x", newline="") as f:
        writer = None
        for item in records:
            for entry in item.get("files", []):
                name = entry["key"]
                if not name.endswith((".zip", ".tsv")) or (
                    item["id"] == 25127131 and "mdcath" not in name
                ):
                    continue
                row = inspect(item, entry)
                if not writer:
                    writer = csv.DictWriter(f, fieldnames=list(row), lineterminator="\n")
                    writer.writeheader()
                writer.writerow(row)
                f.flush()
