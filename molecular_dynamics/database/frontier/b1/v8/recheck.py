"""Verify article attachments using independent BioStudies listings and byte comparisons."""

import csv
import json
import sys
from pathlib import Path

import literature as lib


def repeat(out):
    for url in [
        "https://api.datacite.org/dois?query=O69315&resource-type-id=dataset&page%5Bsize%5D=10",
        "https://zenodo.org/api/records?q=files.key%3A1kwgA03&size=10",
    ]:
        name = "recheck-" + url.split("/")[2]
        r = lib.fetch((name, url))
        r["n"] = ""
        if r["status"] == "200":
            j = json.loads((lib.cache / name).read_bytes())
            r["n"] = j["meta"]["total"] if "datacite" in url else j["hits"]["total"]
        yield r
    for item in csv.DictReader((out / "assets.csv").open()):
        if item["count"] != "1":
            continue
        pmc = item["file"].split("-")[0]
        name = pmc + "-mirror"
        r = lib.fetch(
            (name, "https://www.ebi.ac.uk/biostudies/files/S-EPMC" + pmc + "/" + item["files"])
        )
        r["n"] = ""
        if r["status"] == "200":
            r["n"] = int(
                (lib.cache / name).read_bytes() == (lib.cache / (pmc + "-extra")).read_bytes()
            )
        yield r


if __name__ == "__main__":
    lib.cache = Path(sys.argv[1])
    out = Path(sys.argv[2])
    lib.save(out / "recheck.csv", list(repeat(out)))
