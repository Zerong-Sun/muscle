"""Verify supplement containers using signatures, leaving original files and extensions intact."""

import csv
import hashlib
import zipfile
from pathlib import Path

HERE = Path(__file__).resolve().parent


def identify(path):
    with path.open("rb") as stream:
        prefix = stream.read(1024)
    if prefix.startswith(b"PK") and zipfile.is_zipfile(path):
        with zipfile.ZipFile(path) as z:
            names = set(z.namelist())
            assert z.testzip() is None
            for key, kind in [
                ("xl/workbook.xml", "xlsx"),
                ("word/document.xml", "docx"),
                ("ppt/presentation.xml", "pptx"),
            ]:
                if key in names:
                    return kind
        return "zip"
    if b"%PDF-" in prefix:
        return "pdf"
    for key, kind in [
        (b"\xff\xd8\xff", "jpeg"),
        (b"II*\0", "tiff"),
        (b"MM\0*", "tiff"),
        (b"\xd0\xcf\x11\xe0", "ole"),
        (b"\x89PNG", "png"),
        (b"{\\rtf", "rtf"),
    ]:
        if prefix.startswith(key):
            return kind
    return "text" if b"\0" not in prefix else "unknown"


def inspect():
    with (HERE / "documents.csv").open() as f:
        docs = [r for r in csv.DictReader(f) if r["kind"] == "supplement"]
    for r in docs:
        p = Path(r["local_file"])
        assert hashlib.sha256(p.read_bytes()).hexdigest() == r["sha256"]
        ext = p.suffix.lower()[1:]
        kind = identify(p)
        expected = {
            "doc": "ole",
            "xls": "ole",
            "tif": "tiff",
            "jpg": "jpeg",
            "txt": "text",
            "csv": "text",
        }.get(ext, ext)
        yield dict(
            pmcid=r["pmcid"],
            filename=r["filename"],
            sha256=r["sha256"],
            extension=ext,
            container=kind,
            status="consistent" if kind == expected else "review",
        )


if __name__ == "__main__":
    data = list(inspect())
    with (HERE / "formats.csv").open("w", newline="") as fp:
        w = csv.DictWriter(fp, fieldnames=list(data[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(data)
