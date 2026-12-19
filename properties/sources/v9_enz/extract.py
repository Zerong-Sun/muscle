"""Verify the nine archived papers. Reproduce graphical estimates from manual coordinates."""

import csv
import hashlib
import io
import sys
from pathlib import Path
from xml.etree import ElementTree as ET

HERE = Path(__file__).resolve().parent
SRC = HERE.parent
ROOT = SRC.parents[1]


def read(p):
    with p.open() as fp:
        return list(csv.DictReader(fp))


def save(name, data):
    fp = io.StringIO()
    w = csv.DictWriter(fp, list(data[0]), lineterminator="\n")
    w.writeheader()
    w.writerows(data)
    result = fp.getvalue().encode()
    if "--write" in sys.argv:
        (HERE / name).write_bytes(result)
    if result != (HERE / name).read_bytes():
        raise ValueError(name)
    print(name, len(data))


def checked(r):
    p = ROOT / r["local_file"]
    if hashlib.sha256(p.read_bytes()).hexdigest() != r["sha256"]:
        raise ValueError(p)
    return p


ids = {
    r["pmcid"] for r in read(SRC / "v8_enz/review.csv") if r["decision"] in ("graph", "unresolved")
}
assert ids <= {r["pmcid"] for r in read(ROOT / "evaluations/2026-12-18/v8/followup.csv")}
decisions = read(HERE / "review.csv")
assert len(decisions) == len(ids) == 9 and ids == {r["pmcid"] for r in decisions}
media = {}
docs = {}
for r in read(SRC / "v6_literature/documents.csv"):
    if r["pmcid"] in ids:
        p = checked(r)
        if r["kind"] == "article":
            docs[r["pmcid"]] = ET.parse(p)
        if r["pmcid"] == "PMC5355875" and r["kind"] == "supplement":
            media[r["pmcid"], "S10"] = r["sha256"]
for r in read(SRC / "v8_enz/graphics.csv"):
    if r["pmcid"] in ids:
        checked(r)
        media[r["pmcid"], r["figure"]] = r["sha256"]
assert len(docs) == 9 and len(media) == 10
points = []
checks = []


def plot(
    n,
    fig,
    panel,
    material,
    temp,
    ph,
    y0,
    y100,
    times,
    xx,
    yy,
    flag="graph_estimate",
    basis="tick",
    minute_error="",
    kind="heat",
):
    pm = "PMC" + str(n)
    loc = "Supplement PDF p11 Fig S10" if fig == "S10" else f"Fig {fig}{panel}"
    for t, x, y in zip(times, xx, yy, strict=True):
        points.append(
            dict(
                pmcid=pm,
                series=f"{pm}|{fig}{panel}|{material}|{temp}|{ph}",
                material=material,
                temperature_c=temp,
                ph=ph,
                time_min=t,
                residual_pct=round(100 * (y0 - y) / (y0 - y100), 1),
                quality=flag,
                locator=loc,
                x_px=x,
                y_px=y,
                zero_y_px=y0,
                hundred_y_px=y100,
                readout_3px_pp=round(300 / (y0 - y100), 2),
                axis_basis=basis,
                readout_3px_min=minute_error,
                axis_type=kind,
                source_sha256=media[pm, str(fig)],
            )
        )


# Different categorical time grids on the two neighboring panels.
for temp, yy in [(55, [43, 44]), (60, [74, 114]), (65, [134, 134])]:
    plot(11430584, 3, "B", "Xynst", temp, "", 155, 40, [5, 10], [363, 385], yy)
for temp, yy in [(55, [37, 39]), (60, [42, 44])]:
    plot(
        11430584,
        3,
        "C",
        "Fig 3C",
        temp,
        "",
        155,
        40,
        [120, 240],
        [728, 750],
        yy,
        flag="near_overlap",
    )
plot(11430584, 3, "C", "Fig 3C", 65, "", 155, 40, [2.5, 5], [594, 617], [39, 53])
# Page rendered as a whole at 144 dpi using pdftoppm. Scale x = 315 + 0.8 t.
for label, yy in [
    ("filled square", [441, 444, 459, 471]),
    ("open circle", [560, 585, 624, 654]),
    ("up triangle", [542, 543, 593, 625]),
    ("down triangle", [507, 558, 642, 669]),
    ("open square", [452, 473, 509, 529]),
]:
    plot(
        5355875,
        "S10",
        "",
        label,
        40,
        6.5,
        742,
        425,
        [30, 60, 300, 600],
        [339, 363, 555, 795],
        yy,
        basis="linear_pdf",
        minute_error=3.75,
    )
for temp, yy in [(40, [203, 148]), (60, [171, 176]), (70, [346, 311])]:
    plot(
        11156721,
        2,
        "b",
        "Lac-Rh",
        temp,
        "",
        537,
        148,
        [30, 60],
        [1028, 1106],
        yy,
        flag="figure_conflict" if temp == 40 else "graph_estimate",
    )
# The intermediate time labels are read from the x coordinate, not the text.
plot(
    9091645,
    9,
    "d",
    "Fig 9d",
    55,
    "",
    569,
    332,
    [120, 240],
    [460, 489],
    [346, 363],
    flag="time_estimate",
    basis="linear",
    minute_error=12.59,
)
for ph, yy in [
    (8, [450, 455]),
    (9, [426, 434]),
    (10, [448, 491]),
    (11, [464, 480]),
    (12, [494, 500]),
]:
    plot(
        9817002,
        3,
        "D",
        "Lip54q",
        45,
        ph,
        545,
        406,
        [60, 120],
        [463, 504],
        yy,
        kind="pH",
        flag="near_overlap" if ph in [8, 10] else "graph_estimate",
    )
plot(9817002, 3, "F", "Lip54q", 60, 7.8, 807, 668, [60, 120], [463, 504], [796, 801])


def check(n, par, phrase, fig, panel, marker, x, y, y0, y100, time, reason):
    pm = "PMC" + str(n)
    paragraph = " ".join("".join(docs[pm].findall(".//body//p")[par - 1].itertext()).split())
    assert phrase in paragraph, (pm, phrase)
    checks.append(
        dict(
            pmcid=pm,
            locator=f"Fig {fig}{panel}, body p{par}",
            marker=marker,
            time_min=time,
            x_px=x,
            y_px=y,
            zero_y_px=y0,
            hundred_y_px=y100,
            residual_pct=round(100 * (y0 - y) / (y0 - y100), 1),
            readout_3px_pp=round(300 / (y0 - y100), 2),
            source_phrase=phrase,
            review_note_zh=reason,
            quality="quarantine",
            source_sha256=media[pm, str(fig)],
        )
    )


for panel, x, y, y0, y100 in [("c", 101, 346, 561, 336), ("d", 510, 401, 559, 335)]:
    check(
        6556019,
        13,
        "65 °C for 12 h",
        3,
        panel,
        "blue square",
        x,
        y,
        y0,
        y100,
        30,
        "两图均标60度，温度归属不清。",
    )
check(
    11438973,
    26,
    "80% decrease at 6 h",
    8,
    "",
    "red open circle",
    179,
    514,
    549,
    101,
    360,
    "正文对应剩余约20%，图读约8%。",
)
check(
    11438973,
    26,
    "96 h",
    8,
    "",
    "red filled circle",
    672,
    127,
    549,
    101,
    4320,
    "横轴按图约72小时，正文称96小时。",
)
check(
    11277018,
    13,
    "75% after 4 h",
    3,
    "B",
    "blue circle",
    688,
    131,
    225,
    116,
    240,
    "正文数值接近误差棒下端，低于点中心。",
)
check(
    3462767,
    12,
    "about 95% of the original",
    3,
    "",
    "black square",
    187,
    334,
    361,
    15,
    10,
    "正文称剩余约95%，与图不符。",
)
check(
    11156721, 26, "retained 80%", 2, "b", "black circle", 950, 251, 537, 148, 0, "起点远低于100%。"
)
check(
    11156721,
    26,
    "retained 80%",
    2,
    "b",
    "black circle",
    1572,
    189,
    537,
    148,
    240,
    "末点与正文概述有差异。",
)
assert {r["pmcid"] for r in points} == {
    r["pmcid"] for r in decisions if r["decision"] == "extracted"
}
assert len(points) == len({(r["series"], r["time_min"]) for r in points})
for s in {r["series"] for r in points}:
    times = sorted(r["time_min"] for r in points if r["series"] == s)
    assert times[0] * 2 == times[1]
save("graph_points.csv", points)
save("conflicts.csv", checks)
