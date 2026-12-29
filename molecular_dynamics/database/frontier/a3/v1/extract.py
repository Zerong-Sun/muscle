"""Recover paired experimental markers from Figure 2I, excluding fitted lines."""

import argparse
import csv
import hashlib
import io
from pathlib import Path

HERE = Path(__file__).resolve().parent
PDF_SHA256 = "d3f2cafab5f73f7458337ed038df5ff0a2baa97ed48a8796627d762c36a6f2fd"
SOURCE = "https://pure.rug.nl/ws/portalfiles/portal/46953708/PNAS_2017_Fuertes_E6342_51.pdf"


def points(pdf):
    import fitz

    data = pdf.read_bytes()
    if hashlib.sha256(data).hexdigest() != PDF_SHA256:
        raise ValueError("Source edition differs, review page and tick coordinates")
    counts = {"D": 0, "N": 0}
    with fitz.open(stream=data, filetype="pdf") as doc:
        for d in doc[3].get_drawings():
            r = d["rect"]
            if not (
                d["type"] == "fs"
                and 376 < r.x0 < 453
                and 172 < r.y0 < 249
                and 3.4 < r.width < 3.6
                and 3.4 < r.height < 3.6
            ):
                continue
            red, green, blue = d["fill"]
            if not (blue > 0.90 and 0.51 < red < 0.85):
                raise ValueError("Unexpected marker")
            group = "N" if green > 0.5 else "D"
            counts[group] += 1
            x = (r.x0 + r.x1) / 2
            y = (r.y0 + r.y1) / 2
            rg = 1 + 4 * (x - 382.7525) / (447.0885 - 382.7525)
            eff = (246.4183 - y) / (246.4183 - 175.0773)
            yield f"{group}{counts[group]:02d}", group, x, y, rg, eff
    if counts != {"D": 8, "N": 7}:
        raise ValueError(f"Unexpected counts {counts}")


def extract(pdf, output):
    rows = list(points(pdf))
    for filename, columns, indices in (
        ("guinier.csv", ["id", "buffer", "x_pt", "rg_nm"], (2, 4)),
        ("efficiency.csv", ["id", "buffer", "y_pt", "efficiency"], (3, 5)),
    ):
        buf = io.StringIO()
        w = csv.writer(buf, lineterminator="\n")
        w.writerow(columns)
        for row in rows:
            w.writerow([*row[:2], f"{row[indices[0]]:.4f}", f"{row[indices[1]]:.4f}"])
        if output is None:
            if buf.getvalue() != (HERE / "inputs" / filename).read_text():
                raise ValueError(filename)
        else:
            with (output / filename).open("x") as f:
                f.write(buf.getvalue())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("pdf", type=Path, help=SOURCE)
    parser.add_argument("--output", type=Path, help="Default: check the two stored tables")
    args = parser.parse_args()
    extract(args.pdf, args.output)
