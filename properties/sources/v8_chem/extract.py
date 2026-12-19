"""Recheck v0.8 antibody sources against archived PMC files and frozen graph readings."""

import csv
import hashlib
import io
import zipfile
from pathlib import Path
from xml.etree import ElementTree as ET

BASE = Path(__file__).resolve().parent
FIG = Path("outputs/properties/v8/work/chem")


def read(path):
    with path.open() as fp:
        return list(csv.DictReader(fp))


def verify(name, rows, write):
    content = io.StringIO()
    writer = csv.DictWriter(content, fieldnames=list(rows[0]), lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    p = BASE / (name + ".csv")
    if write and not p.exists():
        p.write_text(content.getvalue())
    if p.read_bytes() != content.getvalue().encode():
        raise ValueError(p)
    print(name, len(rows))


def text(node):
    return " ".join("".join(node.itertext()).split())


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def extract():
    cohort = {
        r["pmcid"] for r in read(BASE.parent / "v7_chem/review.csv") if r["decision"] == "candidate"
    }
    decisions = read(BASE / "review.csv")
    assert len(cohort) == len(decisions) == 18 and cohort == {r["pmcid"] for r in decisions}
    docs = {}
    for row in read(BASE.parent / "v6_literature/documents.csv"):
        pm = row["pmcid"]
        if pm not in cohort:
            continue
        path = Path(row["local_file"])
        if digest(path) != row["sha256"]:
            raise ValueError(path)
        docs[pm, path.suffix] = path

    def table(pm, n):
        root = ET.parse(docs["PMC" + pm, ".xml"])
        return [[text(c) for c in r] for r in root.findall(".//table-wrap")[n - 1].findall(".//tr")]

    rows = []

    def add(
        pm, material, arm, channel, endpoint, raw, loc, unit="%", error_type="", quality="reported"
    ):
        val, _, spread = raw.strip("%*").partition("±")
        if val in ("ND", "NA", "-"):
            quality = {"ND": "not_detected", "NA": "not_applicable", "-": "no_peak"}[val]
            val = ""
        if val:
            float(val)
        if spread:
            float(spread)
        rows.append(
            dict(
                pmcid="PMC" + pm,
                material=material,
                arm=arm,
                channel=channel,
                endpoint=endpoint,
                raw=raw,
                value=val.strip(),
                unit=unit,
                error=spread.strip(),
                error_type=error_type if spread else "",
                locator=loc,
                quality=quality,
            )
        )

    pm = "10215015"
    a = table(pm, 1)
    for i, r in enumerate(a[2:]):
        for j, v in enumerate(r[-6:]):
            add(
                pm,
                "mAb-a",
                f"pH {5 + i // 2}, {r[-7]}",
                "charge" if j < 3 else "chemical",
                a[1][j],
                v,
                f"Table 1 r{i + 3} c{4 + j}",
            )
    pm = "10525203"
    a = table(pm, 2)
    for i, r in enumerate(a[2:]):
        for j, v in enumerate(r[1:]):
            add(
                pm,
                "mAb",
                r[0],
                "chemical",
                [*a[1], "N-terminal clipping"][j],
                v,
                f"Table 2 r{i + 3} c{2 + j}",
                quality="fraction_conflict",
            )
    for k, v in zip("BCDEFG", "84 77 87 93 93 94".split(), strict=True):
        add(
            pm,
            "mAb",
            k,
            "function",
            "ELISA relative potency",
            v,
            "Figure 6B printed label " + k,
            quality="fraction_conflict",
        )
    pm = "10761137"
    with zipfile.ZipFile(docs["PMC" + pm, ".docx"]) as f:
        tables = ET.fromstring(f.read("word/document.xml")).findall(".//{*}tbl")
    for n in (1, 6):
        a = [[text(c) for c in tr.findall("{*}tc")] for tr in tables[n - 1].findall("{*}tr")]
        for i, r in enumerate(a[1:]):
            for j, v in enumerate(r[1:]):
                add(
                    pm,
                    "mAb1",
                    "PAA " + r[0],
                    "physical",
                    a[0][j + 1],
                    v,
                    f"Table S{n} r{i + 2} c{j + 2}",
                    "°C" if n == 1 else "%",
                    "as_reported",
                )
    pm = "11684140"
    a = table(pm, 4)
    for i, r in enumerate(a[2:]):
        for j, v in enumerate(r[1:]):
            add(
                pm,
                r[0],
                "overall",
                "chemical",
                "extent " + a[1][j],
                v,
                f"Table IV r{i + 3} c{j + 2}",
                quality="gradient_note" if "*" in v else "reported",
            )
    pm = "13509498"
    a = table(pm, 3)
    for i, r in enumerate(a[2:]):
        for j, v in enumerate(r[3:]):
            add(
                pm,
                a[1][j],
                "glycation",
                "chemical",
                r[0],
                v,
                f"Table 3 r{i + 3} c{j + 4}",
                error_type="SD n=3",
            )
    pm = "5384710"
    a = table(pm, 2)
    for i, r in enumerate(a[2:]):
        for j, v in enumerate(r[1:]):
            add(pm, "mAb-A", r[0], "chemical", a[1][j + 1], v, f"Table 2 r{i + 3} c{j + 2}")
    pm = "5397608"
    for i, r in enumerate(table(pm, 3)[1:]):
        for j, v in enumerate(r[-2:]):
            add(
                pm,
                "study material " + str(i + 1),
                f"40 °C, {180 * j} days",
                "physical",
                "monomer area",
                v,
                f"Table 3 r{i + 2} c{j + 3}",
            )
    pm = "7153825"
    a = table(pm, 1)
    for i, r in enumerate(a[2:]):
        for j, v in enumerate(r[-3:]):
            add(
                pm,
                r[-4],
                f"{25 + 15 * (i // 5)} °C, 3 months",
                "chemical",
                a[1][2 + j],
                v,
                f"Table 1 r{i + 3} c{j + 3}",
            )
    for pm, mat, ch in [("7299211", "trastuzumab", "charge"), ("8070435", "mAb1", "physical")]:
        a = table(pm, 1)
        for i, r in enumerate(a[1:]):
            for j, v in enumerate(r[1:]):
                add(pm, mat, r[0], ch, a[0][j + 1], v, f"Table 1 r{i + 2} c{j + 2}")
    pm = "7467420"
    a = table(pm, 1)
    assert a[-1][0] == "MS"
    for j, v in enumerate(a[-1][1:]):
        add(
            pm,
            a[0][j + 1].split()[0],
            "treated",
            "chemical",
            "MS Met(O)",
            v,
            f"Table 1 MS c{j + 2}",
            error_type="as_reported",
        )
    pm = "8541347"
    a = table(pm, 1)
    for k in (0, 1):
        temps = ["initial", "4 °C"] + ([] if k else ["4 °C"]) + ["25 °C"] * 2 + ["40 °C"] * 2
        start = 3 + 4 * k
        for i, r in enumerate(a[start : start + 3]):
            for j, (t, v, m) in enumerate(
                zip(temps, r[-len(temps) :], a[start - 1][2:], strict=True)
            ):
                add(
                    pm,
                    a[start][0],
                    f"{r[-len(temps) - 1]}, {t}, {m}",
                    "formulation",
                    "residual moisture",
                    v,
                    f"Table 1 LMU{k + 1} row{i + 1} data{j + 1}",
                    error_type="SD of mean, n=3 vials",
                )
    assert {r["pmcid"] for r in rows} == {
        r["pmcid"] for r in decisions if r["decision"] == "extracted"
    }
    assert len(rows) == len({(r["pmcid"], r["locator"]) for r in rows})
    return rows


def graph():
    for f, h in (
        ("f4.jpg", "d55fdf474e43154b6697f3735710d33fa496c5cc759e47862689d1817f6d3ddb"),
        ("10525203_6.jpg", "747ec743208ec19762dee9d84598cb1a14e313c417a2cdf0af8275db4e342c6f"),
    ):
        if digest(FIG / f) != h:
            raise ValueError(f)
    rows = []
    for ph, ys in [(5, [82, 193, 199]), (6, [72, 116, 122]), (7, [57, 57, 57])]:
        for h, x, y in zip([0, 48, 120], [60, 149, 282], ys, strict=True):
            assert abs((x - 60) * 150 / 278 - h) < 0.6
            val = round(100 - (y - 57) * 60 / 185)
            rows.append(
                dict(
                    pmcid="PMC10215015",
                    material="mAb-a",
                    ph=ph,
                    hours=h,
                    estimate_pct=val,
                    low_pct=val - 2,
                    high_pct=val + 2,
                    buffer={5: "NaAc", 6: "Histidine-HCl", 7: "Tris-HCl"}[ph],
                    pixel_x=x,
                    pixel_y=y,
                    quality="digitized",
                    denominator="untreated mAb-a",
                    locator=f"Fig 4A pH{ph} {h}h",
                )
            )
    return rows


if __name__ == "__main__":
    import sys

    write = "--init" in sys.argv
    verify("facs", graph(), write)
    verify("readouts", extract(), write)
