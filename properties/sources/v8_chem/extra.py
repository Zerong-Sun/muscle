"""Digitized binding panels, independent of the older 18-paper review."""

import json
import sys
from pathlib import Path
from xml.etree import ElementTree as ET

from extract import FIG, digest, verify


def manifest():
    rows = []
    for p in sorted(FIG.glob("*.jpg")):
        if p.name == "f4.jpg":
            pm, n = "PMC10215015", 4
        else:
            tag, num = p.stem.split("_")
            pm = tag if tag.startswith("PMC") else "PMC" + tag
            n = int(num)
        old = not p.name.startswith("PMC")
        folder = Path("outputs/properties/v6" if old else "outputs/properties/v8")
        folder_docs = folder / "documents" / ("20261218" if old else "20261218v8") / "open" / pm
        folder_meta = folder / "cache" / ("20261218" if old else "20261218v8") / "metadata"
        paper = json.loads((folder_meta / (pm + ".json")).read_text())["records"][0]
        xml = next(folder_docs.glob("*.xml"))
        f = (
            ET.parse(xml)
            .findall(".//fig")[n - 1]
            .find(".//graphic")
            .attrib["{http://www.w3.org/1999/xlink}href"]
        )
        if "." not in f:
            f += ".jpg"
        url = f"https://pmc-oa-opendata.s3.amazonaws.com/{xml.stem}/{f}"
        assert p.read_bytes().startswith(b"\xff\xd8") and paper["pmcid"] == pm
        rows.append(
            dict(
                pmcid=pm,
                figure=n,
                filename=f,
                url=url,
                license=paper["license_code"],
                sha256=digest(p),
                size=p.stat().st_size,
                local_file=str(p),
                xml_sha256=digest(xml),
            )
        )
    return rows


def curves():
    # Pixel centers from the original JPEGs, top left = (0,0).
    # Y calibration: two major labeled ticks, interpolation in percentage points.
    panels = [
        (
            "PMC6824449",
            "SB5",
            "2a",
            "TNF-alpha FRET",
            "aged",
            25,
            [0, 14, 28],
            [99, 343, 588],
            (36, 150, 253, 50),
            [(150, 152, 157), (145, 150, 154), (150, 161, 156)],
        ),
        (
            "PMC6824460",
            "SB3",
            "9b",
            "HER2 FRET",
            "diluted",
            5,
            [0, 7, 14, 21, 28],
            [452, 525, 599, 672, 745],
            (53, 140, 194, 60),
            [(109, 137, 136, 125, 130), (119, 132, 140, 115, 131), (122, 125, 145, 131, 134)],
        ),
        (
            "PMC6824460",
            "SB3",
            "9c",
            "HER2 FRET",
            "diluted",
            25,
            [0, 7, 14, 21, 28],
            [57, 132, 206, 281, 355],
            (293, 140, 434, 60),
            [(350, 371, 384, 367, 369), (358, 369, 379, 372, 371), (362, 377, 386, 360, 379)],
        ),
        (
            "PMC10011347",
            "SB11",
            "2f",
            "VEGF ELISA",
            "in-use",
            5,
            [0, 21, 42],
            [460, 523, 583],
            (639, 150, 804, 50),
            [(717, 720, 724), (717, 731, 725), (717, 739, 715)],
        ),
        (
            "PMC10011347",
            "SB11",
            "1f",
            "VEGF ELISA",
            "unopened",
            30,
            [0, 1, 2],
            [452, 596, 736],
            (544, 150, 706, 50),
            [(623, 627, 636), (604, 626, 632), (615, 628, 624)],
        ),
    ]
    rows = []
    for pm, material, panel, assay, form, temp, time, xs, cal, batches in panels:
        ya, va, yb, vb = cal
        for i, ys in enumerate(batches, 1):
            batch = ["batch1_PC", "batch2_PP", "batch2_PC"][i - 1] if panel == "2f" else f"batch{i}"
            name = f"{material}_{form}_{temp}C_{batch}"
            for k, (t, x, y) in enumerate(zip(time, xs, ys, strict=True)):
                month = panel == "1f"
                est = round(va + (y - ya) * (vb - va) / (yb - ya))
                # Mark near-overlapping traces; retain wider inclusive envelope.
                close = [a[k] for a in batches if abs(y - a[k]) <= 7]
                span = 4 if panel == "2a" else 3
                lo = min(est - span, round(va + (max(close) - ya) * (vb - va) / (yb - ya)) - 2)
                hi = max(est + span, round(va + (min(close) - ya) * (vb - va) / (yb - ya)) + 2)
                rows.append(
                    dict(
                        pmcid=pm,
                        material=material,
                        series=name,
                        time_h="" if month else t * 24,
                        estimate_pct=est,
                        low_pct=lo,
                        high_pct=hi,
                        quality="month_only" if month else "digitized",
                        locator=f"Fig {panel} {batch} {t}" + (" mo" if month else " d"),
                        time_month=t if month else "",
                        assay=assay,
                        denominator="reference standard",
                        temperature_c=temp,
                        formulation=form,
                        batch=batch,
                        pixel_x=x,
                        pixel_y=y,
                        near_overlap=int(len(close) > 1),
                    )
                )
    assert len(rows) == 57 and len({r["series"] for r in rows if r["time_h"] != ""}) == 12
    return rows


if __name__ == "__main__":
    write = "--init" in sys.argv
    verify("extra_binding", curves(), write)
    verify("figures", manifest(), write)
