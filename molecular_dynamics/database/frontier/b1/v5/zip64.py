"""Read the ZIP64 directory via verified byte ranges, without fetching payloads."""

import csv
import io
import struct
import sys
import zipfile

import requests

URL = "https://zenodo.org/records/23936269/files/ensembits_cr_zenodo.zip?download=1"
SIZE = 25517306185


def fetch(start):
    with requests.get(
        URL, headers={"Range": f"bytes={start}-{SIZE-1}"}, stream=True, timeout=100
    ) as resp:
        assert resp.status_code == 206
        assert resp.headers["Content-Range"] == f"bytes {start}-{SIZE-1}/{SIZE}"
        data = resp.raw.read(SIZE - start + 1)
        assert len(data) == SIZE - start
        return data


tail = fetch(SIZE - 4096)
pos = tail.rfind(b"PK\x06\x06")
assert pos >= 0
_, _, _, _, _, _, count, _, length, start = struct.unpack_from("<4sQHHIIQQQQ", tail, pos)
assert 0 < SIZE - start < 70_000_000
with zipfile.ZipFile(io.BytesIO(fetch(start))) as z:
    assert len(z.filelist) == count
    names = [x for x in z.namelist() if "1kwg" in x.lower()]
    with open(sys.argv[1], "x", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(["url", "directory_bytes", "entries", "pdb_hits", "domain_hits", "name"])
        for name in names or [""]:
            writer.writerow(
                [URL, length, count, len(names), sum("1kwga03" in x.lower() for x in names), name]
            )
