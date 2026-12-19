"""Validate archived source cells and transcribe published residual-activity data."""

import csv
import hashlib
import sys
from pathlib import Path
from xml.etree import ElementTree as ET

HERE = Path(__file__).resolve().parent
SRC = HERE.parent


def read(p):
    with p.open() as f:
        return list(csv.DictReader(f))


def save(name, rows):
    path = HERE / name
    import io

    stream = io.StringIO()
    w = csv.DictWriter(stream, list(rows[0]), lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
    out = stream.getvalue().encode()
    if "--write" in sys.argv:
        path.write_bytes(out)
    elif out != path.read_bytes():
        raise ValueError(path)
    print(name, len(rows))


ids = {r["pmcid"] for r in read(SRC / "v7_enz/review.csv") if r["decision"] == "candidate"}


def validate(r):
    p = Path(r["local_file"])
    if hashlib.sha256(p.read_bytes()).hexdigest() != r["sha256"]:
        raise ValueError(p)
    return p


docs = {
    r["pmcid"]: ET.parse(validate(r))
    for r in read(SRC / "v6_literature/documents.csv")
    if r["pmcid"] in ids and r["kind"] == "article"
}
assert len(docs) == 28
rows = []


def add(pm, par, fig, material, temp, values, denom, note=""):
    pm = "PMC" + str(pm)
    node = docs[pm].findall(".//body//p")[par - 1]
    text = " ".join("".join(node.itertext()).split())
    for t, x, q in values:
        assert x + "%" in text, (x, text)
        rows.append(
            dict(
                pmcid=pm,
                series=f"{pm}|{material}|{temp}",
                material=material,
                temperature_c=temp,
                time_min=t,
                residual_pct=x,
                relation="=",
                quality=q,
                locator=f"Fig {fig}, JATS body p{par}",
                source_quote=x + "%",
                denominator=denom,
                note_zh=note,
            )
        )


for label, t, early, late, flag in [
    ("K64N", 60, "49.23", "29.84", False),
    ("K68T", 75, "51.44", "41.47", False),
    ("WT", 25, "53.28", "5.34", True),
    ("D66T", 20, "48.90", "4.44", True),
]:
    add(
        7063977,
        17,
        "4B",
        "Lipr27RCL " + label,
        60,
        [(t, early, "figure_conflict" if flag else "reported"), (90, late, "reported")],
        "Fig 4B zero-time relative activity",
        "早期与图上位置不符，暂不成对。" if flag else "按材料的最适酸碱条件测定。",
    )
add(
    8520190,
    14,
    "1d",
    "TlGa15B-GA1",
    75,
    [(10, "60.6", "reported"), (30, "24.6", "reported")],
    "relative enzymatic activity",
    "图中无零时实测点。",
)
for form, values in [
    ("free", ["95.2", "92.2", "89.9", "71.6"]),
    ("immobilized", ["93.4", "87.1", "86.7", "82.1"]),
]:
    qual = "reported" if form == "free" else "figure_conflict"
    add(
        9583313,
        28,
        "6A",
        "CmBAM " + form,
        4,
        [
            (t * 1440, x, qual if t != 30 else "duration_review" if form == "free" else qual)
            for t, x in zip([7, 10, 14, 30], values, strict=True)
        ],
        "initial activity",
        "按第7、10、14、30天换算。正文另有两周表述，30天单列。固定化组与图6A多个时点不符。",
    )
save("timepoints.csv", rows)
graphs = read(HERE / "graphics.csv")
for g in graphs:
    if "--images" in sys.argv:
        validate(g)
    assert g["pmcid"] in ids
pts = []


def plot(pm, fig, panel, t, origin, full, material, temp, x1, x2, y1, y2):
    pm = "PMC" + str(pm)
    assert any(g["pmcid"] == pm and g["figure"] == str(fig) for g in graphs)
    for minute, x, y in [(t, x1, y1), (t * 2, x2, y2)]:
        pts.append(
            dict(
                pmcid=pm,
                series=f"{pm}|{fig}{panel}|{material}|{temp}",
                material=material,
                temperature_c=temp,
                time_min=minute,
                residual_pct=round(100 * (origin - y) / (origin - full)),
                quality="graph_estimate",
                locator=f"Fig {fig}{panel}",
                x_px=x,
                y_px=y,
                zero_y_px=origin,
                hundred_y_px=full,
                readout_3px_pp=round(300 / (origin - full), 2),
            )
        )


for form, a, b in [("free", 187, 174), ("complex", 131, 219)]:
    plot(10201518, 6, "", 1440, 480, 216, form, 40, 442, 717, a, b)
for temp, a, b in [(20, 76, 88), (30, 102, 191), (40, 193, 363), (50, 414, 432)]:
    plot(8116177, 5, "A", 1440, 441, 53, "PesXyn10A no salt", temp, 389, 618, a, b)
for label, a, b in [("WT", 119, 166), ("DSB2", 84, 128), ("DSB3", 79, 122)]:
    plot(6479618, 3, "a", 60, 259, 19, "EGLII " + label + " CMC", 70, 152, 250, a, b)
for label, a, b in [("WT", 136, 168), ("DSB2", 113, 136), ("DSB3", 106, 136)]:
    plot(6479618, 3, "b", 60, 260, 21, "EGLII " + label + " glucan", 70, 529, 628, a, b)
for temp, a, b in [(60, 366, 373), (70, 395, 455), (80, 427, 528), (90, 504, 559)]:
    plot(7160368, 4, "C", 60, 569, 368, "CtCel7 glucan", temp, 133, 218, a, b)
for temp, a, b in [(60, 369, 386), (70, 446, 568), (80, 510, 568), (90, 567, 568)]:
    plot(7160368, 4, "D", 60, 569, 366, "CtCel7 xylan", temp, 513, 598, a, b)
for label, a, b in [("TfXyl10A", 534, 559), ("TfXyl10AdC", 550, 574), ("TfXyl10A-CD", 583, 582)]:
    plot(9459120, 2, "F", 30, 597, 484, label, 80, 561, 656, a, b)
for form, a, b in [("E", 370, 438), ("P", 182, 255)]:
    plot(8929556, 7, "", 60, 460, 24, "rXynT6-" + form, 55, 296, 524, a, b)
for form, a, b in [
    ("CFXyl3", 535, 535),
    ("EcsXyl1", 592, 598),
    ("EcsXyl2", 576, 579),
    ("EcsXyl3", 501, 505),
    ("EcsXyl4", 441, 428),
]:
    plot(9669568, 4, "C", 30, 625, 412, form, 70, 124, 169, a, b)
save("graph_points.csv", pts)
reviews = read(HERE / "review.csv")
assert len(reviews) == 28 and {r["pmcid"] for r in reviews} == ids
assert {r["pmcid"] for r in reviews if r["decision"] == "extracted"} == {
    r["pmcid"] for r in rows + pts
}
assert len(graphs) == 35 and len({g["pmcid"] for g in graphs}) == 27
assert len({(g["pmcid"], g["figure"]) for g in graphs}) == len(graphs)
assert len({(r["series"], r["time_min"]) for r in rows + pts}) == len(rows + pts)
assert len([r for r in rows if r["quality"] == "reported"]) == 11
for series in {g["series"] for g in pts}:
    first, second = sorted([g["time_min"] for g in pts if g["series"] == series])
    assert first * 2 == second
(pdf,) = [
    r
    for r in read(SRC / "v6_literature/documents.csv")
    if r["pmcid"] == "PMC5355875" and r["kind"] == "supplement"
]
if "--images" in sys.argv:
    validate(pdf)
