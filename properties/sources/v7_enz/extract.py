"""Auditable read-only extraction of published industrial enzyme measurements."""

import argparse
import csv
import hashlib
import io
import re
from collections import Counter
from pathlib import Path
from xml.etree import ElementTree as ET

HOME = Path(__file__).resolve().parent
ROOT = HOME.parents[2]
LIT = HOME.parent / "v6_literature"
TOPICS = {"amylase", "lipase", "xylanase"}


def read(f):
    with f.open(encoding="utf-8", newline="") as fp:
        return list(csv.DictReader(fp))


PAPERS = {
    r["pmcid"]: r
    for r in read(LIT / "papers.csv")
    if r["topic"] in TOPICS and r["review_status"] == "indexed" and r["partition"] == "open"
}
DOCS = {
    r["pmcid"]: r
    for r in read(LIT / "documents.csv")
    if r["pmcid"] in PAPERS and r["kind"] == "article"
}


def xml(pm):
    file = ROOT / DOCS[pm]["local_file"]
    assert "open" in file.parts and pm in file.parts
    assert hashlib.sha256(file.read_bytes()).hexdigest() == DOCS[pm]["sha256"]
    return ET.parse(file)


def txt(t):
    return " ".join("".join(t.itertext()).split())


def table(pm, n):
    t = xml(pm).findall(".//table-wrap")[n - 1]
    return [[txt(c) for c in r] for r in t.findall(".//tr")]


def float_prefix(raw):
    return float(re.match(r"\d+(?:\.\d+)?", raw).group(0))


def save(file, rows, write):
    buf = io.StringIO()
    writer = csv.DictWriter(buf, fieldnames=list(rows[0]), lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    content = buf.getvalue().encode()
    if write and not file.exists():
        file.write_bytes(content)
    if content != file.read_bytes():
        raise ValueError(f"Changed result: {file}")
    print(file.name, len(rows), len({r["pmcid"] for r in rows}))


def thermal():
    output = []

    def add(material, panel, ref, temp, time, unit, tm, where, status="paired"):
        half = (
            ""
            if status == "unmeasured"
            else float_prefix(time.lstrip(">"))
            * {"s": 1 / 60, "min": 1, "h": 60, "day": 1440}[unit]
        )
        if status == "bound":
            assert time.startswith(">")
        if status == "unmeasured":
            assert time.startswith(("–", "-"))
        output.append(
            dict(
                pmcid=pm,
                doi=PAPERS[pm]["doi"],
                material=material,
                panel=f"{pm}|{panel}|{temp}",
                reference=int(ref),
                temperature_c=temp,
                half_life_min="" if half == "" else round(half, 9),
                tm_c=float_prefix(tm),
                tm_method=method,
                half_ph=p1,
                tm_ph=p2,
                half_raw=time,
                tm_raw=tm,
                half_unit=unit,
                locator=where,
                status=status,
                note=note,
            )
        )

    pm = "PMC4347658"
    method, p1, p2 = "apparent DSC", 4.85, 4.85
    note = "按宿主分层。失活与量热缓冲浓度分别为100和50 mM。原表括号为标准差。"
    t = table(pm, 1)
    assert t[1][1:] == ["50°C", "60°C", "65°C", "70°C"]
    for r, (host, enzyme, tm, *times) in enumerate(t[2:], 3):
        for c, (temp, time) in enumerate(zip([50, 60, 65, 70], times, strict=True), 4):
            status = "bound" if time.startswith(">") else "unmeasured" if time == "-" else "paired"
            add(
                f"{host} | {enzyme}",
                host,
                enzyme == "WT",
                temp,
                time,
                "day" if status == "bound" else "h",
                tm,
                f"Table 1 r{r} c{c}, Tm c3",
                status,
            )
    pm = "PMC7435748"
    method, p1, p2 = "CD", "", 8
    note = "表1只含变体。表5亲本来自既往论文，未作为原始对照。"
    t = table(pm, 1)
    assert t[1] == ["60 °C", "70 °C", "80 °C"]
    for r, (name, *row) in enumerate(t[2:], 3):
        for c, (temp, time) in enumerate(zip([60, 70, 80], row[:-1], strict=True), 2):
            add(name, "HT1", False, temp, time, "min", row[-1], f"Table 1 r{r} c{c}, Tm c5")
    pm = "PMC9077275"
    method, p1, p2 = "apparent DSF", "", ""
    note = "荧光法表观熔解温度。失活样品去除聚集体后复测。"
    t = table(pm, 3)
    assert "50 °C" in t[0][2]
    for r, row in enumerate(t[1:], 2):
        add(row[0], "Lip1", row[0] == "WT", 50, row[2], "min", row[1], f"Table 3 r{r} c3, Tm c2")
    pm = "PMC11618197"
    method, p1, p2 = "DSF", 6, 6
    note = "半衰期测定无底物。表2脚注a、b、c分别为天、小时、分钟。"
    tm = table(pm, 1)
    t = table(pm, 2)
    assert [i[0] for i in tm[1:]] == t[1]
    assert "Presented as day" in txt(xml(pm).findall(".//table-wrap")[1])
    for r, (temp, *row) in enumerate(t[2:], 3):
        for c, (name, raw) in enumerate(zip(t[1], row, strict=True), 2):
            unit = {"a": "day", "b": "h", "c": "min"}[raw[-1]]
            add(
                name,
                "X11P",
                name == "X11P",
                int(temp),
                raw,
                unit,
                tm[c - 1][-1],
                f"Table 2 r{r} c{c}, Tm Table 1 r{c} c8",
            )
    pm = "PMC3907472"
    method, p1, p2 = "DSC", 6, ""
    note = "热失活在无底物条件下进行。SoxB 为原始亲本，TfxA 为另一个天然同源蛋白，另列。"
    for n, temp, idx in [(1, 70, 2), (2, 80, 1)]:
        t = table(pm, n)
        assert str(temp) + "°C" in t[0][idx]
        for r, row in enumerate(t[1:], 2):
            status = "unmeasured" if row[idx] == "–a" else "paired"
            add(
                row[0],
                "TfxA" if row[0] == "TfxA" else "SoxB",
                row[0] in ["SoxB", "TfxA"],
                temp,
                row[idx],
                "min",
                row[idx + 1],
                f"Table {n} r{r} c{idx + 1}, Tm c{idx + 2}",
                status,
            )
    pm = "PMC6659274"
    method, p1, p2 = "DSC", "", 5.5
    note = "表1与量热方法的浓度分别为0.05和0.5 mg/mL。保留各自端点，不视作同管。"
    t = table(pm, 1)
    assert "60 °C" in t[0][2]
    for r, row in enumerate(t[1:], 2):
        add(
            row[0],
            "PjxA",
            row[0] == "PjxA",
            60,
            row[2],
            row[2].split()[-1],
            row[3],
            f"Table 1 r{r} c3, Tm c4",
        )
    assert len({(i["panel"], i["material"]) for i in output}) == len(output)
    assert Counter(r["status"] for r in output) == {"paired": 70, "bound": 4, "unmeasured": 11}
    return output


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--write", action="store_true")
    opt = parser.parse_args()
    save(HOME / "thermal.csv", thermal(), opt.write)
