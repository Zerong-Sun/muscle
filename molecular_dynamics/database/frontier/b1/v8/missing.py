"""Retry any unread linked supplemental PDFs through the registered file link."""

import csv
import sys
from pathlib import Path

import fitz
import literature as lib

if __name__ == "__main__":
    out = Path(sys.argv[2])
    lib.cache = Path(sys.argv[1])
    seen = set()
    rows = []
    for item in csv.DictReader((out / "linked_files.csv").open()):
        key = item["file"].split("-")[0]
        if item["pages"] or key in seen:
            continue
        seen.add(key)
        r = lib.fetch((key + "-retry", item["url"]))
        path = lib.cache / r["file"]
        r.update(pages="", domain="", pdb="")
        if r["status"] == "200" and path.read_bytes().startswith(b"%PDF"):
            doc = fitz.open(str(path), filetype="pdf")
            txt = " ".join(p.get_text() for p in doc).lower()
            r.update(pages=len(doc), domain=txt.count("1kwga03"), pdb=txt.count("1kwg"))
        rows.append(r)
    if rows:
        lib.save(out / "missing.csv", rows)
