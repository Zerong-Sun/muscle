"""Count experimental solubility cells in CamSol SI, excluding model scores and lysozyme.

Pass the original DOCX path, or its uncompressed word/document.xml part.
Example: python3 inspect_camsol.py camsol.docx > camsol.csv
Source https://pmc.ncbi.nlm.nih.gov/articles/PMC10025429/ Supplementary Table S4.
"""

import csv
import hashlib
import sys
import xml.etree.ElementTree as ET
import zipfile
from pathlib import Path

URL = "https://pmc-oa-opendata.s3.amazonaws.com/PMC10025429.1/camsol_ph_si_r1_bbad004.docx"
HASH = "17483f677acfc489777a4a606d8fb9a31a757a84f2fb61aa5f93d275cbccd8ce"


def audit(file):
    if file.suffix == ".xml":
        raw = file.read_bytes()
    else:
        with zipfile.ZipFile(file) as arc:
            raw = arc.read("word/document.xml")
    if hashlib.sha256(raw).hexdigest() != HASH:
        raise ValueError("Document XML version differs")
    root = ET.fromstring(raw)
    table = root.findall(".//{*}tbl")[3]
    rows = [
        ["".join(x.itertext()).strip() for x in tr.findall("{*}tc")]
        for tr in table.findall("{*}tr")
    ]
    if rows[1][:3] != ["Name", "pH", "PEG1/2"]:
        raise ValueError("Wrong columns")
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(
        [
            "article",
            "table",
            "docx_tr_1based",
            "material",
            "category",
            "ph",
            "type",
            "numeric_midpoint",
            "xml_sha256",
            "docx_url",
        ]
    )
    for i, row in enumerate(rows[2:], 3):
        name, ph, mid, lo, hi = row[:5]
        if name == "Lysozyme":
            continue
        category = "antibody" if name.startswith(("DesAb", "mAb")) else "other_non_enzyme"
        label = mid
        numeric = False
        if mid not in ("Soluble", "Precipitated"):
            if not float(lo) <= float(mid) <= float(hi):
                raise ValueError(f"Check interval in row {i}")
            label = "PEG1/2"
            numeric = True
        elif lo or hi:
            raise ValueError("Unexpected interval")
        writer.writerow(
            ["PMC10025429", "S4", i, name, category, ph, label, int(numeric), HASH, URL]
        )


if __name__ == "__main__":
    audit(Path(sys.argv[1]))
