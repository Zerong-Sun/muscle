"""Read the public nightly metadata snapshot without extracting archive paths."""

import hashlib
import sys
import tarfile
import time
from pathlib import Path

import requests

from archive import now, write

url = "https://static.mdrepo.org/metadata/mdrepo-metadata-latest.tar.gz"


def read(cache, out):
    for i in range(3):
        row = dict(
            time=now(),
            url=url,
            status="",
            size="",
            sha256="",
            members="",
            domain="",
            pdb="",
            protein="",
        )
        try:
            with requests.get(url, stream=True, timeout=(16, 90)) as res:
                row["status"] = res.status_code
                if res.ok:
                    p = cache / "nightly.tar.gz"
                    with p.open("wb") as f:
                        for data in res.iter_content(1 << 18):
                            f.write(data)
                            if f.tell() > 500000000:
                                raise ValueError("size limit")
                    row.update(
                        size=p.stat().st_size, sha256=hashlib.sha256(p.read_bytes()).hexdigest()
                    )
                    names = []
                    with tarfile.open(p, "r|gz") as t:
                        count = 0
                        for m in t:
                            if not m.isfile():
                                continue
                            assert m.size < 10_000_000
                            count += 1
                            blob = m.name.lower().encode() + b"\n" + t.extractfile(m).read().lower()
                            if any(k in blob for k in (b"1kwg", b"o69315")):
                                names.append(
                                    dict(
                                        member=m.name,
                                        domain=int(b"1kwga03" in blob),
                                        pdb=int(b"1kwg" in blob),
                                        protein=int(b"o69315" in blob),
                                    )
                                )
                    if names:
                        write(out / "linked.csv", names)
                    row.update(
                        members=count,
                        **{k: sum(x[k] for x in names) for k in ["domain", "pdb", "protein"]},
                    )
                    yield row
                    return
        except Exception as exc:
            row["status"] = type(exc).__name__
        yield row
        time.sleep(4)


if __name__ == "__main__":
    cache, out = map(Path, sys.argv[1:])
    write(out / "nightly.csv", list(read(cache, out)))
