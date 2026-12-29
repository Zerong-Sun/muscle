"""Optional online re-extraction from pinned open-access files. Never saves the PDFs."""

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
XML = "9b74c570fcf908bb175c7405abff81238c35a6281b92c5656aea1a43419f4de2"
PDF = "4722e541e2ab7c1c3dee1019beb6d49169e0427b3efff6745f4d6b7eb98672f2"
HERE = Path(__file__).resolve().parent


def fetch(name, signature):
    raw = subprocess.check_output(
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
    if hashlib.sha256(raw).hexdigest() != signature:
        raise ValueError("The upstream file changed")
    return raw


def load(name):
    with (HERE / name).open() as handle:
        return list(csv.DictReader(handle))


def table():
    root = ET.fromstring(fetch("PMC12042054.1.xml", XML))
    values = {}
    for row in root.findall(".//table-wrap[@id='tbl1']//tbody/tr"):
        label, value, *_ = ["".join(cell.itertext()) for cell in row]
        if value != "ND":
            values[label.split("/")[1]] = list(map(float, value.split("±")))
    for row in load("hsqc.csv"):
        if values.pop(row["K"]) != [
            float(row[k]) for k in ("dG_kcal_per_mol", "spread_kcal_per_mol")
        ]:
            raise ValueError("Table 1 mismatch")
    if values:
        raise ValueError("Missing temperatures")


def markers():
    with fitz.open(stream=fetch("au5c00185_si_001.pdf", PDF), filetype="pdf") as doc:
        raster = doc.extract_image(doc[2].get_images()[0][0])["image"]
    im = np.array(Image.open(io.BytesIO(raster)))
    if im.shape != (1211, 857, 3):
        raise ValueError("Unexpected Figure S1 dimensions")
    count = 0
    for row in load("peaks.csv"):
        x = int(row["x"])
        if abs(x - (227 + (int(row["K"]) - 275) * (625 - 227) / 40)) > 1.5:
            raise ValueError("Check horizontal calibration")
        rgb = im[53:250, x - 2 : x + 3].astype(float).mean(1)
        idx = np.flatnonzero(rgb.max(1) - rgb.min(1) > 48)
        clusters = np.split(idx, np.where(np.diff(idx) > 1)[0] + 1)
        # At 283 K, adjacent green and blue discs touch. Split on their hue transition.
        if row["K"] == "283":
            c = clusters[0]
            green = rgb[c, 1] > rgb[c, 2]
            clusters = [c[green], c[~green], *clusters[1:]]
        keys = [k for k in row if k.endswith("_y")]
        if len(clusters) != 4 or len(keys) != 4:
            raise ValueError("Check marker overlap")
        for i, name in enumerate(keys):
            c = clusters[i]
            if not len(c) or abs(c.mean() + 53 - float(row[name])) > 0.5:
                raise ValueError(f"Marker differs at {row['K']} K, {name}")
            count += 1
    return count


if __name__ == "__main__":
    table()
    print(f"Matched Table 1 and {markers()} markers in Figure S1.")
