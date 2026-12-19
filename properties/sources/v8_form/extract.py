"""Recreate audited reads from pinned JATS files and calibrated figures."""

import csv
import hashlib
import re
from pathlib import Path
from xml.etree import ElementTree as ET

ROOT = Path(__file__).resolve().parent


def load(path):
    with path.open() as fp:
        return list(csv.DictReader(fp))


def save(name, rows):
    with (ROOT / (name + ".csv")).open("w", newline="") as fp:
        writer = csv.DictWriter(fp, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    print(name, len(rows))


def txt(x):
    return " ".join("".join(x.itertext()).split())


review = load(ROOT / "review.csv")
ids = {r["pmcid"] for r in review}
assert len(ids) == len(review) == 21
assert ids == {
    r["pmcid"]
    for g in ("form", "history")
    for r in load(ROOT.parent / f"v7_{g}" / "review.csv")
    if r["decision"] == "candidate"
}
docs = {}
for rec in load(ROOT.parent / "v6_literature/documents.csv"):
    if rec["kind"] == "article" and rec["pmcid"] in ids:
        data = Path(rec["local_file"]).read_bytes()
        assert hashlib.sha256(data).hexdigest() == rec["sha256"]
        docs[rec["pmcid"][3:]] = ET.fromstring(data)
assert len(docs) == 21
for rec in load(ROOT / "figures.csv"):
    assert hashlib.sha256(Path(rec["local_file"]).read_bytes()).hexdigest() == rec["sha256"]


def table(pm, n=1):
    return [
        [txt(c) for c in tr] for tr in docs[pm].findall(".//table-wrap")[n - 1].findall(".//tr")
    ]


def para(pm, i):
    return txt(docs[pm].findall(".//body//p")[i])


def time_series():
    pm = "11343937"
    rows = []
    for arm, ph, con, temp, salt, fig, levels in [
        ("pH3.5", 3.5, 1, "RT", "", "2", [(0, 95.3, 20), (24, 96.1, 25), (168, 95.3, 25)]),
        ("pH5.5", 5.5, 1, "RT", "", "2", [(0, 91.2, 22), (24, 91.2, 27), (168, 94.1, 27)]),
        ("pH7.5", 7.5, 1, "RT", "", "2", [(0, 89.9, 22), (6, 89.6, 27), (168, 91.6, 27)]),
        (
            "RT1",
            5.5,
            1,
            "RT",
            "none",
            "5/6/7",
            [(0, 88.4, 34), (72, 93.8, 40), (168, 94.9, 34), (720, 96.1, 34)],
        ),
        (
            "RT10",
            5.5,
            10,
            "RT",
            "none",
            "6",
            [(0, 86.1, 36), (120, 89.8, 36), (168, 89.8, 36), (720, 87.9, 36)],
        ),
        ("40C", 5.5, 1, "40", "none", "7", [(0, 87.7, 39), (72, 95.8, 39), (720, 95.7, 37)]),
        ("Na150", 5.5, 1, "RT", "150 mM NaCl", "5", [(0, 88.0, 31), (720, 94.1, 31)]),
        ("Na500", 5.5, 1, "RT", "500 mM NaCl", "5", [(0, 87.9, 31), (720, 93.7, 31)]),
        ("Arg150", 5.5, 1, "RT", "150 mM Arg-HCl", "5", [(0, 88.1, 31), (720, 94.3, 31)]),
    ]:
        for hour, value, i in levels:
            assert str(value) in para(pm, i)
            rows.append(
                dict(
                    pmcid="PMC" + pm,
                    material="bsAb A",
                    arm=arm,
                    ph=ph,
                    buffer="McIlvaine" if fig == "2" else "50 mM histidine-HCl",
                    added_salt=salt,
                    protein_mg_ml=con,
                    temperature_c_or_RT=temp,
                    hour=hour,
                    sec_monomer_pct=value,
                    quality="text_figure_conflict" if (arm, hour) == ("pH5.5", 24) else "reported",
                    locator=f"Fig {fig} A results, body p[{i}]",
                )
            )
    assert len(rows) == 26
    return rows


def graph():
    rows = []
    for fig, material, arm, ph, week, xs, ys in [
        (4, "mAb1", "Glu5.5", 5.5, 1, [156, 244, 331, 419, 506, 594], [52, 65, 133, 166, 187, 203]),
        (4, "mAb1", "Glu7", 7, 1, [156, 244, 331, 419, 506, 594], [52, 74, 146, 192, 219, 250]),
        (
            5,
            "mAb3",
            "Glu5.5",
            5.5,
            1,
            [134, 200, 267, 334, 400, 467, 533, 599],
            [88, 124, 158, 176, 214, 235, 242, 256],
        ),
        (
            5,
            "mAb3",
            "HCl5.5",
            5.5,
            1,
            [134, 200, 267, 334, 400, 467, 533, 599],
            [154, 199, 235, 253, 274, 294, 309, 323],
        ),
        (
            6,
            "mAb4",
            "Glu5.5",
            5.5,
            3,
            [137, 205, 273, 341, 409, 477, 545, 613],
            [65, 155, 149, 187, 197, 216, 234, 247],
        ),
        (
            6,
            "mAb4",
            "HCl5.5",
            5.5,
            3,
            [137, 205, 273, 341, 409, 477, 545, 613],
            [64, 133, 146, 183, 194, 211, 227, 241],
        ),
    ]:
        y_top, y_bottom, bottom = (9, 368, 30) if fig == 5 else (9, 376, 90)
        scale = (100 - bottom) / (y_bottom - y_top)
        for n, (x, y) in enumerate(zip(xs, ys, strict=True)):
            overlap = (fig == 4 and n == 0) or (fig == 6 and n in [0, 2, 3, 4, 5, 7])
            px = 6 if overlap else 4
            rows.append(
                dict(
                    pmcid="PMC4162492",
                    material=material,
                    arm=arm,
                    temperature_c=40,
                    ph=ph,
                    week=week + n,
                    hour=(week + n) * 168,
                    sec_monomer_pct=round(100 - (y - y_top) * scale, 2),
                    uncertainty_pp=round(px * scale, 3),
                    quality="overlap" if overlap else "digitized",
                    x_px=x,
                    y_px=y,
                    y100_px=y_top,
                    ybottom_px=y_bottom,
                    bottom_pct=bottom,
                    tolerance_px=px,
                    locator=f"Fig {fig} gr{fig}.jpg",
                )
            )
    for material, vals in [
        (
            "mAb1",
            [
                (74, 106),
                (92, 100.5),
                (111, 101),
                (139, 98),
                (158, 93.5),
                (177, 94),
                (206, 106.5),
                (224, 102),
                (243, 102),
                (272, 101.5),
                (291, 99),
                (310, 98),
            ],
        ),
        (
            "mAb2",
            [
                (454, 108.5),
                (474, 102),
                (493, 101.5),
                (521, 98),
                (539, 99),
                (557, 100.5),
                (587, 109),
                (605, 103),
                (623, 102),
                (652, 102),
                (671, 101.5),
                (690, 99.5),
            ],
        ),
    ]:
        for idx, (x, y) in enumerate(vals):
            arm = ["His", "AS", "BSF", "HSF"][idx // 3]
            week = idx % 3
            rows.append(
                dict(
                    pmcid="PMC8224624",
                    material=material,
                    arm=arm,
                    temperature_c=40 if arm == "His" else 37,
                    ph=6.0 if arm == "His" else 7.4,
                    week=week,
                    hour=week * 168 if week else 0.5,
                    sec_monomer_pct=round(100 - (y - 84) * 10 / 58.5, 2),
                    uncertainty_pp=round(2 * 10 / 58.5, 3),
                    quality="digitized",
                    x_px=x,
                    y_px=y,
                    y100_px=84,
                    ybottom_px=142.5,
                    bottom_pct=90,
                    tolerance_px=2,
                    locator="Fig 4 " + ("A" if material == "mAb1" else "B") + " middle panel",
                )
            )
    assert len({(r["pmcid"], r["material"], r["arm"], r["hour"]) for r in rows}) == len(rows) == 68
    return rows


def measurements():
    rows = []

    def add(pm, m, arm, name, val, unit, loc, raw=None, err=None, flag="reported"):
        rows.append(
            dict(
                pmcid="PMC" + pm,
                material=m,
                arm=arm,
                endpoint=name,
                value=val,
                unit=unit,
                raw=raw if raw is not None else val,
                reported_error=err,
                quality=flag,
                locator=loc,
            )
        )

    pm = "10710995"
    t2, t3 = table(pm, 2), table(pm, 3)
    assert (
        {r[0] for r in t2[2:]}
        == {r[0] for r in t3[2::6]}
        == {r[0] for r in table(pm, 4)[2:]} - {"Ipilimumab"}
    )
    conditions = ["Control", "Heat", "Pneumatic"]
    for i, r in enumerate(t2[2:], 3):
        for j, raw in enumerate(r[1:]):
            a, b = re.fullmatch(r"([\d.]+) \(± ([\d.]+)\)", raw).groups()
            add(
                pm,
                r[0],
                conditions[j % 3],
                "relative_absorbance_" + str([550, 410, 340][j // 3]) + "nm",
                a,
                "relative",
                f"Table 2 r{i} c{j + 2}",
                raw,
                b,
            )
    for i in range(6, 61, 6):
        for j, raw in enumerate(t3[i][1:]):
            v = raw.replace(",", "") if raw != "NA" else None
            sd = t3[i + 1][j + 1].replace(",", "") if v is not None else None
            add(
                pm,
                t3[i - 4][0],
                conditions[j % 3],
                "particles_ge_" + str([10, 25][j // 3]) + "um",
                v,
                "count",
                f"Table 3 r{i + 1}-{i + 2} c{j + 2}",
                raw,
                sd,
                "reported" if v else "not_available",
            )
    pm = "12406249"
    for i, r in enumerate(table(pm)[2:], 3):
        add(pm, r[0], "BCM", "Tm", r[1], "°C", f"Table 1 r{i} c2-3", err=r[2])
        add(pm, r[0], "65 °C", "aggregation_k", r[7], "min^-1", f"Table 1 r{i} c8-9", err=r[8])
        add(pm, r[0], "65 °C", "initial_rate", r[10], "min^-1", f"Table 1 r{i} c11")
    pm = "10519368"
    for i, r in enumerate(table(pm)[1:], 2):
        for j, a in enumerate(table(pm)[0][2:], 2):
            val = r[j]
            add(
                pm,
                "mAb-X",
                a,
                "relative_sulfation_" + r[1],
                val if val != "ND" else None,
                "%",
                f"Table 1 r{i} c{j + 1}",
                val,
                flag="reported" if val != "ND" else "ND",
            )
    pm = "8523659"
    for i, r in enumerate(table(pm)[1:], 2):
        val, err = r[1].split(" ± ")
        add(pm, r[0], "scan", "Tm", val, "°C", f"Table 1 r{i} c2", r[1], err)
        val = r[4].replace(" × 10–", "e-")
        assert 0 < float(val) < 1
        add(
            pm,
            r[0],
            "SPR",
            "KD",
            val,
            "M",
            f"Table 1 r{i} c5",
            r[4],
            flag="conflict" if r[0] == "Z18" else "reported",
        )
    pm = "4162492"
    for m, i, ref in [("mAb1", 19, 99.0), ("mAb3", 21, 99.1), ("mAb4", 23, 98.9)]:
        assert f"{ref}%" in para(pm, i)
        add(
            pm,
            m,
            "both formulations",
            "time_zero_monomer",
            ref,
            "%",
            f"Fig {(i - 11) // 2} caption",
        )
    pm = "5064455"
    for n, val in enumerate([5.27, 5.01, 5.15, 5.03, 4.97, 4.85]):
        assert f"{n}Fru–{val} kbar" in para(pm, 42)
        add(
            pm,
            "ubiquitin",
            f"{n}Fru",
            "pressure_midpoint",
            val,
            "kbar",
            "Fig 4 caption",
            flag="reported_fit",
        )
    pm = "5302320"
    for salt, val, err in [("no salt", 80.1, 0.77), ("1 M CaCl2", 93.4, 0.89)]:
        raw = f"{val}% ± {err}%"
        assert raw in para(pm, 8)
        add(
            pm,
            "β-Lg",
            salt,
            "DD_400MPa",
            val,
            "%",
            "Fig 1 results, body p[8]",
            raw,
            err,
            "definition_review",
        )
    pm = "10764553"
    assert "45 min (Figure 3C)" in para(pm, 25)
    add(pm, "LQBG8", "75 °C", "half_life", 45, "min", "Fig 3C results, body p[25]")
    pm = "10894483"
    for m, v, t in [
        ("wt–TLL", 44, None),
        ("M11", 65, 10.53),
        ("M21", 54, 6.01),
        ("M01", 30, -2.88),
        ("M10", 27, -2.98),
        ("M12", 20, -3.37),
    ]:
        assert f"{v}%" in para(pm, 22)
        add(
            pm,
            m,
            "50 °C 12 h",
            "residual_activity",
            v,
            "% of initial",
            "Fig 4b results, body p[22]",
        )
        if t:
            assert str(abs(t)) in para(pm, 20)
            add(pm, m, "DSF", "delta_tm", t, "°C", "Fig 4a results, body p[20]")
    # Table 2 is a flat image in JATS. Manual transcription, no interpolation.
    numeric = """1 19.9 16.3 19.7
1a 28.4 20.5 26.6
1b 3 23.8 0.5
1c 13.5 18.8 3.4
2 26 12.9 10.5
2a 24 11.0 6.4
2b 17 7.5 5
2c 0 0.1 5
2d 24 12.1 9
3 1.4 0.8 0.5
4 0.8 5.5 0.4
5 1.1 2 0.6
6 0.7 -3.6 0.5
7 0.7 -2.7 0.6
8 1.3 0.3 0.8
9 0.5 -3.5 0.5
13 14.3 13.5 6.2
14 12 12.2 5.6
15 14.4 9.8 6.3
16 16.4 11.3 6.9
10 22.8 19 23.4
11 20.4 13.7 22.4
12 23.2 19.4 23.7"""
    for j, line in enumerate(numeric.splitlines(), 1):
        m, *v = line.split()
        for a, value in zip(["C6N30", "H6N30", "PBS"], v, strict=True):
            add(
                "9291693",
                "Mab " + m,
                a,
                "PS-SINS shift",
                value,
                "pwl shift",
                f"Table 2 body r{j} {a}",
                flag="image_table",
            )
    assert len(rows) == 304
    return rows


if __name__ == "__main__":
    datasets = {"monomer": time_series(), "graph": graph(), "readouts": measurements()}
    assert {row["pmcid"] for data in datasets.values() for row in data} == {
        r["pmcid"] for r in review if r["decision"] == "extracted"
    }
    for name, items in datasets.items():
        save(name, items)
