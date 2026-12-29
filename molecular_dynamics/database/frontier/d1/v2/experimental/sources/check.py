"""Optional source audit. Download two pinned files to memory only."""

import csv
import hashlib
import io
import subprocess
import xml.etree.ElementTree as ET
from pathlib import Path

import fitz
import numpy as np
from PIL import Image

BASE = "https://pmc-oa-opendata.s3.amazonaws.com/PMC12042054.1/"
HERE = Path(__file__).resolve().parent


def fetch(name, sha256):
    data = subprocess.check_output(
        [
            "curl",
            "-fsSL",
            "--retry",
            "2",
            "--max-time",
            "40",
            "--max-filesize",
            "2000000",
            BASE + name,
        ]
    )
    if hashlib.sha256(data).hexdigest() != sha256:
        raise ValueError("Source version changed")
    return data


def lookup(name):
    with (HERE / name).open() as f:
        return {r["K"]: r for r in csv.DictReader(f)}


def table():
    raw = fetch(
        "PMC12042054.1.xml", "9b74c570fcf908bb175c7405abff81238c35a6281b92c5656aea1a43419f4de2"
    )
    root = ET.fromstring(raw)
    thermal = lookup("thermal.csv")
    for row in root.findall(".//table-wrap[@id='tbl1']//tbody/tr"):
        k, nmr, _, fluor, _ = ["".join(cell.itertext()) for cell in row]
        if nmr == "ND":
            continue
        ref = thermal.pop(k.split("/")[1])
        for method, text in (("nmr", nmr), ("fluor", fluor)):
            value, pm = map(float, text.replace("–", "-").split("±"))
            if (value, pm) != (float(ref[method + "_kcal_mol"]), float(ref[method + "_pm"])):
                raise ValueError("Mismatch in Table 1")
    if thermal:
        raise ValueError("Missing temperatures")
    print("Matched Table 1 thermodynamic estimates and ± columns")


def figure():
    raw = fetch(
        "au5c00185_si_001.pdf", "4722e541e2ab7c1c3dee1019beb6d49169e0427b3efff6745f4d6b7eb98672f2"
    )
    with fitz.open(stream=raw, filetype="pdf") as doc:
        raster = doc.extract_image(doc[2].get_images()[0][0])["image"]
    image = np.array(Image.open(io.BytesIO(raster)))
    if image.shape != (1211, 857, 3):
        raise ValueError("Unexpected Figure S1 dimensions")
    for r in lookup("area.csv").values():
        x = int(r["x"])
        c = image[53:250, x - 2 : x + 3].astype(float).mean(1)
        idx = np.flatnonzero(c.max(1) - c.min(1) > 48)
        clusters = np.split(idx, np.where(np.diff(idx) > 1)[0] + 1)
        # Highest-y pair of dots in the top panel. Pink (HD1) is below yellow (HD2).
        for j, key in enumerate(("Ile79_HD1_y", "Ile93_HD2_y")):
            g = clusters[-1 - j]
            if abs(g.mean() + 53 - float(r[key])) > 1:
                raise ValueError("Review Figure S1 markers")
    print("Matched 10 Figure S1 marker positions within 1 pixel")


if __name__ == "__main__":
    table()
    figure()
