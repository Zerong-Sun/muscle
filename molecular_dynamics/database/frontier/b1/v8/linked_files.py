"""Read supplemental PDFs registered for articles returned by the mdCATH query."""

import csv
import sys
from pathlib import Path

import fitz
import literature as lib


def checks(out):
    with (out / "linked.csv").open() as f:
        for r in csv.DictReader(f):
            pmc = r["file"].split("-")[0]
            for i, name in enumerate(r["files"].split(" | ")):
                if not name.endswith(".pdf"):
                    continue
                urls = ["https://www.ebi.ac.uk/biostudies/files/S-EPMC" + pmc + "/" + name]
                if name.startswith("4"):
                    doi = (
                        "10.1038/s41597-024-04140-z"
                        if name.startswith("41597")
                        else "10.1038/s42004-025-01737-0"
                    )
                    urls.append(
                        "https://static-content.springer-cdn.net/esm/art%3A"
                        + doi.replace("/", "%2F")
                        + "/MediaObjects/"
                        + name
                    )
                for j, url in enumerate(urls):
                    key = f"{pmc}-{i}-{j}"
                    row = lib.fetch((key, url))
                    row.update(pages="", domain="", structure="", protein="")
                    path = lib.cache / key
                    if row["status"] == "200" and path.read_bytes().startswith(b"%PDF"):
                        doc = fitz.open(str(path), filetype="pdf")
                        txt = " ".join(p.get_text() for p in doc).lower()
                        row.update(
                            pages=len(doc),
                            domain=txt.count("1kwga03"),
                            structure=txt.count("1kwg"),
                            protein=txt.count("o69315"),
                        )
                    yield row
                    if row["pages"]:
                        break


if __name__ == "__main__":
    lib.cache = Path(sys.argv[1])
    out = Path(sys.argv[2])
    lib.save(out / "linked_files.csv", list(checks(out)))
