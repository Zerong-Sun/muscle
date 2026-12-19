"""Recover reported supplementary values and manual chart calibrations for v0.9."""

import csv
import hashlib
import io
import re
import sys
import zipfile
from pathlib import Path
from xml.etree import ElementTree as ET

import pymupdf

ROOT = Path(__file__).resolve().parent


def load(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def verify(path):
    assert hashlib.sha256(Path(path["local_file"]).read_bytes()).hexdigest() == path["sha256"]


def check(name, rows):
    buf = io.StringIO()
    w = csv.DictWriter(buf, fieldnames=list(rows[0]), lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
    path = ROOT / (name + ".csv")
    if "--write" in sys.argv:
        path.write_bytes(buf.getvalue().encode())
    assert path.read_bytes() == buf.getvalue().encode()
    print(name, len(rows))


def sources():
    expected = {
        r["pmcid"]
        for g in ["chem", "form"]
        for r in load(ROOT.parent / f"v8_{g}/review.csv")
        if r["decision"] == "graph"
    }
    assert len(expected) == 8
    docs = load(ROOT.parent / "v6_literature/documents.csv")
    for r in docs:
        if r["pmcid"] in expected:
            verify(r)
    for file in (
        ROOT / "figures.csv",
        ROOT.parent / "v8_form/figures.csv",
        ROOT.parent / "v8_chem/figures.csv",
    ):
        for r in load(file):
            if r["pmcid"] in expected:
                verify(r)
    return expected, docs


def pressure(docs):
    pm = "PMC10705890"
    (asset,) = [r["local_file"] for r in docs if r["pmcid"] == pm and r["kind"] == "supplement"]
    with zipfile.ZipFile(asset) as z:
        data = z.read("foods-2700030-supplementary.pdf")
    records = []
    with pymupdf.open(stream=data, filetype="pdf") as pdf:
        for i in range(1, 7):
            text = pdf[i].get_text()
            assert f"Table S{i}." in text
            parts = text.split("Sample")
            assert len(parts) == (3 if i == 2 else 4)
            for j, section in enumerate(parts[1:]):
                lines = [s.strip() for s in section.splitlines() if s.strip()]
                assert lines[0] == "pH"
                phs = [s for s in lines[1:8] if s != "-"]
                metric, unit = [
                    ("diameter", "nm"),
                    ("zeta_potential", "mV"),
                    ("surface_hydrophobicity", "x10^5"),
                ][0 if i == 2 else j]
                body = lines[8:]
                for passes in range(4):
                    label = body.pop(0)
                    assert re.fullmatch("[A-Z]+[0-3][CP]?", label) and str(passes) in label, label
                    for ph in phs:
                        raw = body.pop(0)
                        m = re.fullmatch(r"([A-Z]*)\s*([-0-9.]+)\s*±\s*([0-9.]+)\s*([a-z]*)", raw)
                        assert m, (i, raw)
                        records.append(
                            dict(
                                pmcid=pm,
                                table=f"S{i}",
                                block=j + 1,
                                sample=label,
                                formulation=[
                                    "WPI",
                                    "pectin_ambiguous",
                                    "WPI/HMP",
                                    "WPI/LMP",
                                    "WPI/HMP",
                                    "WPI/LMP",
                                ][i - 1],
                                passes=passes,
                                dhp_mpa=100 if passes else "",
                                heat_after_dhp_or_control=int(i >= 5),
                                process_ph="4.5",
                                final_ph=ph,
                                metric=metric,
                                unit=unit,
                                raw=raw,
                                mean=m[2],
                                sd=m[3],
                                replicates=3,
                                quality="duplicate_label" if i == 2 else "reported",
                                locator=f"S{i} PDF p{i + 1} block {j + 1} {label} pH {ph}",
                            )
                        )
                assert not any("±" in row for row in body)
    assert len(records) == 352
    return records


def pairs(docs):
    pm = "PMC9709354"
    (article,) = [r["local_file"] for r in docs if r["pmcid"] == pm and r["kind"] == "article"]
    rows = ET.parse(article).find(".//table-wrap").findall(".//tr")[1:]
    pixels = {
        30: ([161, 158, 156, 150, 136], [164, 144, 146, 130, 118]),
        35: ([161, 156, 149, 144, 126], [159, 143, 128, 118, 103]),
        40: ([161, 148, 137, 130, 102], [133, 104, 90, 68, 37]),
        45: ([144, 130, 108, 78], [103, 84, 57, 46]),
    }
    pairs = []
    for r in rows:
        temp = int(r[0].text)
        days = [int(s) for s in r[1].text.split(",")]
        for d, a, b in zip(days, *pixels[temp], strict=True):
            # The lowest early points overlap. Intervals here only represent chart resolution.
            overlap = (temp in (30, 35) and d <= 10) or (temp == 40 and d == 3)
            pairs.append(
                dict(
                    pmcid=pm,
                    material="infliximab ASAP",
                    temperature_c=temp,
                    day=d,
                    n57_pct=round((172.5 - a) * 15 / 165.5, 3),
                    free_chain_pct=round((172.5 - b) * 2 / 169.5, 3),
                    n57_x=round(35.5 + d * 249 / 30, 1),
                    n57_y=a,
                    fragment_x=round(352 + d * 254.5 / 30, 1),
                    fragment_y=b,
                    pixel_allowance=5 if overlap else 3,
                    quality="overlap" if overlap else "digitized",
                    locator=f"Table 1 + Fig 5A/B {temp} °C day {d}",
                )
            )
    assert len(pairs) == 19
    return pairs


def graphs():
    rows = []

    def point(pm, fig, material, condition, metric, unit, x, y, scale, overlap=False, tol=2):
        y1, v1, y2, v2 = scale
        factor = (v2 - v1) / (y2 - y1)
        if overlap:
            tol += 2
        rows.append(
            dict(
                pmcid="PMC" + pm,
                material=material,
                condition=condition,
                metric=metric,
                unit=unit,
                value=round(v1 + (y - y1) * factor, 7),
                quality="overlap" if overlap else "digitized",
                x_px=x,
                y_px=y,
                y1_px=y1,
                value1=v1,
                y2_px=y2,
                value2=v2,
                allowance_px=tol,
                allowance_value=round(tol * abs(factor), 7),
                locator=f"Fig {fig} x{x} y{y}",
            )
        )

    def label(mat, fig, metric, unit, v, conflict=False):
        rows.append(
            dict(
                pmcid="PMC12510943",
                material=mat,
                condition="nanoDSF" if fig.startswith("6") else "mass photometry",
                metric=metric,
                unit=unit,
                value=v,
                quality="text_conflict" if conflict else "reported",
                x_px="",
                y_px="",
                y1_px="",
                value1="",
                y2_px="",
                value2="",
                allowance_px="",
                allowance_value="",
                locator=f"Fig {fig} label",
            )
        )

    for i, (a, b) in enumerate(
        zip(
            [113, 71, 83, 105, 119, 59, 186, 126, 67, 137, 42],
            [97, 89, 100, 94, 69, 96, 106, 112, 86, 109, 116],
            strict=True,
        )
    ):
        sample = "TLL" if i == 0 else f"bar {i + 1}"
        point(
            "9408933",
            "3",
            sample,
            "70C 90min",
            "residual_activity",
            "%",
            round(123 + i * 57.4),
            a,
            (11, 75, 248, 50),
        )
        point(
            "9408933",
            "4",
            sample,
            "scan",
            "Tm",
            "degC",
            round(134 + i * 57.9),
            b,
            (16, 105, 220, 85),
        )
    for ph, xs, blue, red, b_scale, k_scale in [
        (
            6,
            [86, 115, 161, 182, 211, 257],
            [101, 110, 172, 186, 188, 187],
            [105, 156, 184, 178, 197, 205],
            (33, 1.6, 184, 0),
            (14, 40, 180, 0),
        ),
        (
            3,
            [416, 445, 491, 512, 541, 587],
            [61, 127, 157, 163, 176, 183],
            [110, 144, 163, 171, 171, 183],
            (11, 12, 179, 0),
            (11, 400, 179, 0),
        ),
    ]:
        for salt, x, b, k in zip([5, 10, 30, 50, 100, 300], xs, blue, red, strict=True):
            cond = f"pH{ph} IS~{salt}mM"
            for metric, y, unit, scale in [
                ("B22", b, "1e-4 mol mL/g^2", b_scale),
                ("kD", k, "mL/g", k_scale),
            ]:
                point(
                    "10561141",
                    "6a" if ph == 6 else "6b",
                    "NISTmAb",
                    cond,
                    metric,
                    unit,
                    x,
                    y,
                    scale,
                    abs(b - k) <= 8,
                )
    for fm, mat, vals in [
        ("6A", "Ab1", [79]),
        ("6A", "Ab1-scFv1", [66, 79]),
        ("6A", "scFv1", [67]),
        ("6B", "bi-scFv2-scFv1", [67]),
        ("6B", "scFv3", [72, 84]),
        ("6B", "scFv4", [71, 84]),
    ]:
        for j, v in enumerate(vals, 1):
            label(mat, fm, f"Ti{j}", "degC", v, mat == "scFv1")
    for mat, peak, kda, count, percent in [
        ("Ab1-scFv1", 1, 214, 6834, 98),
        ("Ab1-scFv1", 2, 429, 172, 2),
        ("Ab1", 1, 156, 9572, 100),
    ]:
        for m, u, v in [
            ("mass", "kDa", kda),
            ("count", "events", count),
            ("fraction", "%", percent),
        ]:
            label(mat, "7", f"peak{peak}_{m}", u, v)
    for head, fig, xs, ys, scale in [
        (
            "high",
            "6E",
            [211, 280, 348, 417, 486, 555, 624, 693],
            [1365, 1342, 1341, 1340, 1365, 1343, 1341, 1340],
            (1307, 100, 1781, 0),
        ),
        (
            "low",
            "6F",
            [1027, 1104, 1181, 1258, 1335, 1412, 1489, 1566],
            [1376, 1365, 1363, 1361, 1373, 1364, 1363, 1362],
            (1312, 100, 1783, 0),
        ),
    ]:
        for j, (x, y) in enumerate(zip(xs, ys, strict=True)):
            syringe = "Alba" if j < 4 else "Stdr"
            point(
                "13736479",
                fig,
                "Gammagard",
                f"{head} headspace {syringe} day{3 * (j % 4)}",
                "SEC_monomer_area",
                "%",
                x,
                y,
                scale,
                tol=3,
            )
    for j, (form, bars, cars) in enumerate(
        [
            ("control", [202, 174, 135, 106], [491, 501, 515, 586]),
            ("HPB", [204, 175, 133, 104], [488, 498, 515, 578]),
            ("PS80 N2021", [205, 173, 128, 89], [488, 501, 519, 583]),
            ("PS80 2021 + HPB", [206, 176, 136, 104], [484, 494, 512, 576]),
        ]
    ):
        for i, (b, c) in enumerate(zip(bars, cars, strict=True)):
            cond = f"50C {form} wk{i + 1}"
            point(
                "9572940",
                "10B",
                "adalimumab",
                cond,
                "SEC_fragment",
                "%",
                237 + 118 * i + 21 * j,
                b,
                (49, 20, 250, 0),
            )
            point(
                "9572940",
                "10C",
                "adalimumab",
                cond,
                "SEC_monomer_recovery",
                "%",
                136 + 145 * i + 21 * j,
                c,
                (448, 110, 618, 50),
            )
    for mat, ys in [
        ("BLG 0.025%", [111, 100, 76, 64, 116, 186, 232, 261]),
        ("GA 0.025%", [124, 124, 130, 118, 147, 204, 229, 245]),
        ("BLG-GA 0.05% 2:1", [131, 129, 140, 182, 211, 227, 235, 255]),
    ]:
        for i, (ph, x, y) in enumerate(
            zip(
                [1.6, 2, 3, 4, 5, 6, 7, 8],
                [289, 308, 356, 403, 451, 499, 546, 594],
                ys,
                strict=True,
            )
        ):
            point(
                "7504125",
                "3a",
                mat,
                "pH" + str(ph),
                "zeta_potential",
                "mV",
                x,
                y,
                (15, 30, 309, -50),
                i in (6, 7) or (i < 2 and not mat.startswith("BLG 0")),
            )
    return rows


if __name__ == "__main__":
    expected, docs = sources()
    datasets = dict(pressure=pressure(docs), paired=pairs(docs), graph=graphs())
    reviewed = load(ROOT / "review.csv")
    assert {r["pmcid"] for r in reviewed if r["decision"] == "extracted"} == expected
    assert {r["pmcid"] for rows in datasets.values() for r in rows} == expected
    for n, rows in datasets.items():
        check(n, rows)
