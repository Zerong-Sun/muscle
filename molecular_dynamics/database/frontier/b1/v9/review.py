"""Compare the public file inventory to the frozen reference, including its PSF."""

import hashlib
import json
import sys
from pathlib import Path

import h5py

from archive import write

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "v4"))
from audit import review

if __name__ == "__main__":
    cache, out = map(Path, sys.argv[1:])
    f = cache / "compsciencelab/data/mdcath_dataset_1kwgA03.h5"
    review(f, out)
    with h5py.File(f) as data:
        d = data["1kwgA03"]
        files = {hashlib.md5(d[k][()]).hexdigest(): k for k in ("psf", "pdb", "pdbProteinAtoms")}
        fields = []

        def describe(k, v):
            if isinstance(v, h5py.Dataset):
                fields.append(
                    dict(
                        key=k,
                        shape=str(v.shape),
                        dtype=str(v.dtype),
                        external=v.is_virtual or bool(v.external),
                        attrs=" ".join(v.attrs.keys()),
                    )
                )

        d.visititems(describe)
        write(out / "fields.csv", fields)
    rows = []
    for k in ["40963", "40965"]:
        record = json.loads((cache / ("mdrepo-" + k)).read_text())
        for group in ("uploaded_files", "processed_files"):
            for item in record[group]:
                rows.append(
                    dict(
                        run=record["slug"],
                        source=record["external_links"][0]["url"],
                        count=record["num_replicates"],
                        kind=group,
                        id=item["id"],
                        file=item["filename"],
                        size=item["file_size_bytes"],
                        md5=item["md5_hash"],
                        h5_field=files.get(item["md5_hash"], ""),
                    )
                )
    write(out / "files.csv", rows)
