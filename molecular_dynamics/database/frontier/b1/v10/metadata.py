"""Save only the public DOI mapping, file names and metadata digests."""

import json
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "v9"))
from directories import look, write

cache, out = map(Path, sys.argv[1:])
rows = []
for key in ["harvard", "domain", "restart"]:
    d = json.loads((cache / ("retry-" + key)).read_text())
    rows.append(
        dict(
            query=key,
            total=d["meta"]["total"],
            results=" | ".join(
                r["id"] + " " + r["attributes"]["titles"][0]["title"] for r in d["data"]
            ),
        )
    )
write(out / "dois.csv", rows)
rec = look(cache, "zenodo", "https://zenodo.org/api/records/23936269")
write(out / "zenodo.csv", [rec])
if str(rec["status"]) == "200":
    data = json.loads((cache / "zenodo").read_text())
    write(
        out / "names.csv",
        [
            dict(doi=data["doi"], name=f["key"], bytes=f["size"], digest=f["checksum"])
            for f in data["files"]
        ],
    )
