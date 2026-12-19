"""Reconstruct historical arm-level readouts from the local v0.6 XML snapshot."""

import argparse
import csv
import hashlib
import io
import re
from collections import Counter
from pathlib import Path
from xml.etree import ElementTree as ET

HOME = Path(__file__).resolve().parent
OLD = HOME.parent / "v6_literature"
BASE = HOME.parents[2] / "outputs/properties/v6/documents/20261218/open"
DOCS = {
    r["pmcid"]: r
    for r in csv.DictReader((OLD / "documents.csv").open())
    if r["kind"] == "article" and "/open/" in r["local_file"]
}
PAPERS = {
    r["pmcid"]: r
    for r in csv.DictReader((OLD / "papers.csv").open())
    if r["review_status"] == "indexed" and r["topic"] in ("chem", "function")
}
assert len(PAPERS) == 34
arms = []
values = []


def text(t):
    return " ".join("".join(t.itertext()).split())


def parse(pm):
    assert pm in PAPERS and pm in DOCS
    row = DOCS[pm]
    f = BASE / pm / row["filename"]
    assert hashlib.sha256(f.read_bytes()).hexdigest() == row["sha256"]
    xml = ET.parse(f)
    assert xml.findtext(".//article-id[@pub-id-type='doi']").lower() == PAPERS[pm]["doi"]
    tables = [
        [[text(c) for c in tr] for tr in t.findall(".//tr")] for t in xml.findall(".//table-wrap")
    ]
    return tables, text(xml.find("./body"))


def arm(
    pm,
    material,
    name,
    role,
    condition,
    ph="",
    temp="",
    hours="",
    linkage="same_arm",
    quality="reported",
    note="",
):
    key = pm + "|" + material + "|" + name
    arms.append(
        dict(
            pmcid=pm,
            doi=PAPERS[pm]["doi"],
            arm_id=key,
            material=material,
            arm=name,
            role=role,
            condition=condition,
            ph=ph,
            temperature_c=temp,
            duration_h=hours,
            linkage=linkage,
            quality=quality,
            note_zh=note,
        )
    )
    return key


def val(key, domain, endpoint, method, site, raw, unit, denom, locator, relation="="):
    number = re.search(r"\d+(?:\.\d+)?(?:[Ee][+-]?\d+)?", raw)
    assert number, raw
    values.append(
        dict(
            pmcid=key.split("|")[0],
            arm_id=key,
            domain=domain,
            endpoint=endpoint,
            method=method,
            site=site,
            raw_value=raw,
            relation=relation,
            magnitude=float(number[0]),
            unit=unit,
            denominator=denom,
            locator=locator,
        )
    )


def handling():
    # Deliberately align by written sample labels, not row number.
    for pm, m, sec_n, elisa_n in [
        ("PMC11435379", "cetuximab", 5, 8),
        ("PMC9025134", "nivolumab", 6, 9),
    ]:
        t, b = parse(pm)
        cet = m == "cetuximab"
        groups = [
            ("heat40", 40, 1),
            ("heat60", 60, 1),
            ("ft1", "", ""),
            ("ft3" if cet else "ft5", "", ""),
            ("shake24", "", 24),
            ("light24", "", 24),
            ("daylight24", "", 24) if cet else ("salt", "", ""),
        ]
        assert "250 W/m2" in b and ("300 rpm" if cet else "300 rounds/min") in b
        sec = {
            r[0]: r[3 if cet else 2]
            for r in t[sec_n - 1][2:]
            if not cet or (len(r) > 1 and r[1] == "Monomer")
        }
        activity = {r[0]: r[1] for r in t[elisa_n - 1][1:]}
        sec_names = (
            [
                "40 °C",
                "60 °C",
                "1 FTC",
                "3 FTC",
                "Agitation 24 h",
                "Accelerated Light 24 h",
                "Daylight 24 h",
            ]
            if cet
            else [
                "40 °C 1 h",
                "60 °C 1 h",
                "FTC 1",
                "FTC 5",
                "Agitation 24 h",
                "Light stress 24 h",
                "NaCl",
            ]
        )
        for i, (label, (c, temp, h)) in enumerate(zip(sec_names, groups, strict=True)):
            name = "Light 24 h" if label == "Light stress 24 h" else label
            note = "5 mg/mL" if cet else "2 mg/mL，1.5 M NaCl" if c == "salt" else "10 mg/mL"
            note += dict(light24="，250 W/m²", shake24="，300 rpm", daylight24="，10 至 31 °C").get(
                c, ""
            )
            if c.startswith("ft"):
                note += "，室温至 −20 °C"
            k = arm(pm, m, label, "treated", c, temp=temp, hours=h, note=note)
            val(
                k,
                "physical",
                "sec_monomer",
                "SEC",
                "",
                sec[label],
                "%",
                "relative SEC abundance",
                f"Table {sec_n}, {label}, monomer",
            )
            val(
                k,
                "function",
                "elisa_binding",
                "ELISA",
                "EGFR" if cet else "PD-1",
                activity[name],
                "%",
                "relative to control sample, 100%",
                f"Table {elisa_n}, {name}",
            )
            if not cet and i < 5:
                gly = t[4][4 + i * 3 : 7 + i * 3]
                assert gly[0][0].replace(",", "") == label
                for j, r in enumerate(gly):
                    val(
                        k,
                        "composition",
                        "glycoform_abundance",
                        "intact MS",
                        r[1 if j == 0 else 0],
                        r[-1],
                        "%",
                        "reported relative abundance of intact glycoforms",
                        f"Table 5, {gly[0][0]}, component {j + 1}",
                    )
                assert abs(sum(float(r[-1]) for r in gly) - 100) < 0.2


def oxidation():
    pm = "PMC6290686"
    t, b = parse(pm)
    assert "Five days of incubation for mAb1" in b and "twenty days of incubation for mAb4" in b
    for i, (mat, h, spr) in enumerate([("mAb1", 120, "19.4 ± 5.7%"), ("mAb4", 480, "6.1 ± 6.0%")]):
        assert spr in b and "40 nM" in b and t[i][2][0] == "AAPH Oxidized"
        k = arm(
            pm,
            mat,
            "AAPH Oxidized",
            "treated",
            "oxidation",
            hours=h,
            linkage="same_arm" if i == 0 else "fraction_review",
            quality="reported" if i == 0 else "fraction_uncertain",
            note="室温，未给数值"
            if i == 0
            else "室温，图 1c 记录分离富集，肽图和 SPR 是否均取同一分离部分待核实",
        )
        for site, v in zip(t[i][0][1:], t[i][2][1:], strict=True):
            val(
                k,
                "chemical",
                "oxidation",
                "tryptic LC-MS/MS",
                site,
                v,
                "%",
                "site-specific oxidation",
                f"Table {i + 1}, AAPH Oxidized, {site}",
            )
        val(
            k,
            "function",
            "spr_equilibrium_binding",
            "SPR",
            "antigen 40 nM",
            spr,
            "%",
            "response relative to respective reference at 40 nM",
            f"Fig. 5{'ab'[i]}, caption",
        )
    pm = "PMC5098445"
    t, b = parse(pm)
    assert "pH 5.0 at 40°C for 24 h" in b and t[3][2][0] == "Trp 94"
    for idx, mat in enumerate(["AK18", "L31D11", "F13B5"]):
        r = next(r for r in t[2] if r[0] == mat)
        for ox in [0, 1]:
            col = 1 + idx * 3 + 2 * ox
            assert t[3][1][col].lower() == (mat + (" oxidized" if ox else "")).lower()
            chem = t[3][2][col]
            kd = r[5 + ox]
            paired = chem != "n/a" and kd != "n.d."
            k = arm(
                pm,
                mat,
                "oxidized" if ox else "untreated",
                "treated" if ox else "reference",
                "oxidation" if ox else "reference",
                *([5, 40, 24] if ox else ["", "", ""]),
                linkage="same_arm" if paired else "one_sided",
                quality="reported"
                if paired
                else "kd_not_determined"
                if kd == "n.d."
                else "site_not_applicable",
                note="XGFR，表 3 KD 与表 4 修饰肽。缺测及不适用不填零",
            )
            if chem != "n/a":
                val(
                    k,
                    "chemical",
                    "oxidation",
                    "ESI-MS",
                    "Trp 94",
                    chem,
                    "%",
                    "modified peptide",
                    f"Table 4, Trp 94, {t[3][1][col]}",
                )
            if kd != "n.d.":
                val(
                    k,
                    "function",
                    "kd",
                    "SPR",
                    "IGF-1R",
                    kd,
                    "M",
                    "absolute equilibrium dissociation constant",
                    f"Table 3, {mat}, KD" + (" ox" if ox else ""),
                )


def accelerated():
    import zipfile
    from collections import defaultdict
    from statistics import mean

    pm = "PMC11225922"
    _, b = parse(pm)
    assert "multiplying relative Rmax and relative KD" in b
    files = {
        item["filename"]: item
        for item in csv.DictReader((OLD / "documents.csv").open())
        if item["pmcid"] == pm
    }
    for mat, num in [("mAb-A", 1816), ("mAb-B", 1813), ("mAb-C", 1818), ("mAb-D", 1815)]:
        filename = f"KMAB_A_2374607_SM{num}.pptx"
        file = BASE / pm / filename
        assert hashlib.sha256(file.read_bytes()).hexdigest() == files[filename]["sha256"]
        with zipfile.ZipFile(file) as z:
            doc = ET.fromstring(z.read("ppt/slides/slide1.xml"))
        ns = "{http://schemas.openxmlformats.org/drawingml/2006/main}"
        pts = defaultdict(list)
        for i, tbl in enumerate(doc.iter(ns + "tbl"), 1):
            rows = [
                [
                    "".join(e.text or "" for e in cell.iter(ns + "t")).strip()
                    for cell in row.findall(ns + "tc")
                ]
                for row in tbl.findall(ns + "tr")
            ]
            assert rows[0][0] == mat
            loc = f"{filename}, slide 1, table {i}"
            if "Binding Kinetics" in rows[0]:
                idx = rows[1].index("Relative Binding Activity")
                for row in rows[2:]:
                    if row[idx - 15]:
                        ph = row[idx - 15]
                    assert row[idx - 14] in ("Initial", "1 Week", "2 Weeks", "4 Weeks")
                    a = row[idx]
                    assert (
                        abs(
                            float(row[idx - 1][:-1]) * float(row[idx - 2][:-1]) / 100
                            - float(a[:-1])
                        )
                        < 0.18
                    )
                    pts[ph, row[idx - 14]].append(
                        (
                            "function",
                            "spr_relative_activity",
                            "SPR",
                            "",
                            a,
                            "relative KD x relative Rmax; same-series initial = 100%",
                            loc,
                        )
                    )
            elif rows[2][0] in ("Aggregates", "Fragments"):
                endpoint = "aggregate" if rows[2][0] == "Aggregates" else "fragment"
                for j in [1, 2, 3]:
                    pts[rows[0][1], rows[1][j]].append(
                        (
                            "physical",
                            endpoint,
                            "SEC" if endpoint == "aggregate" else "nrCE-SDS",
                            "",
                            rows[2][j],
                            "reported relative species fraction",
                            loc,
                        )
                    )
            else:
                for j in range(2, len(rows[0])):
                    if rows[0][j]:
                        ph = rows[0][j]
                    if not rows[1][j]:
                        continue
                    chain = ""
                    for row in rows[2:]:
                        chain = row[0] or chain
                        assert chain and row[j].endswith("%"), row
                        site, attr = row[1].split()
                        pts[ph, rows[1][j]].append(
                            (
                                "chemical",
                                "pyroglutamate" if attr == "pE" else attr.lower(),
                                "peptide mapping",
                                chain + " " + site,
                                row[j],
                                "reported peptide-site fraction",
                                loc,
                            )
                        )
        for (ph_label, week), measurements in sorted(pts.items()):
            ph = float(ph_label.split("/")[0].split()[1])
            hrs = 0 if week == "Initial" else int(week.split()[0]) * 168
            assert ph_label.endswith("/40ºC")
            missing = mat == "mAb-D" and ph == 7.4 and not hrs
            k = arm(
                pm,
                mat,
                ph_label + " " + week,
                "treated" if hrs else "reference",
                "accelerated",
                ph,
                40 if hrs else "",
                hrs,
                linkage="same_arm" if not missing else "physical_function_only",
                quality="reported" if not missing else "no_separate_chemistry",
                note="处理组匹配，未逐次配对。按补充原表相对活性列取均值。"
                if not missing
                else "未重复使用另一 pH 初始修饰比例",
            )
            spr = [x for x in measurements if x[0] == "function"]
            assert len(spr) == (1 if mat == "mAb-D" else 3)
            assert sum(x[1] == "aggregate" for x in measurements) == 1
            assert sum(x[0] == "chemical" for x in measurements) == (
                0 if missing else {"mAb-A": 8, "mAb-B": 5, "mAb-C": 3, "mAb-D": 8}[mat]
            )
            for d, ep, method, site, v, denom, loc in measurements:
                if d == "function":
                    continue
                val(
                    k, d, ep, method, site, v, "%", denom, f"{loc}, {ph_label}, {week}, {site} {ep}"
                )
            d, ep, method, site, v, denom, loc = spr[0]
            val(
                k,
                d,
                ep,
                method,
                site,
                " | ".join(s[4] for s in spr),
                "%",
                denom,
                f"{loc}, {ph_label}, {week}, Relative Binding Activity",
            )
            values[-1]["magnitude"] = round(mean(float(s[4][:-1]) for s in spr), 6)
    pm = "PMC6748592"
    t, b = parse(pm)
    assert "pH (pH 7.5)" in b and t[0][0][1:] == ["WEEK 0", "WEEK 2", "WEEK 4"]
    for row in t[0][1:]:
        mat = row[0]
        if mat.endswith("°C"):
            temp = int(mat[:2])
            continue
        for j, v in enumerate(row[1:]):
            k = arm(
                pm,
                "MAB1 " + mat,
                f"{temp} °C series week {j * 2}",
                "treated" if j else "reference",
                "incubation" if j else "reference",
                7.5,
                temp if j else "",
                j * 336,
                linkage="function_only",
                quality="reported",
                note="表 1 各温度系列分别留存零周，不作为独立材料。表 1 无逐格化学百分比。",
            )
            val(
                k,
                "function",
                "kd",
                "Biacore",
                "CD52 peptide",
                v,
                "nM",
                "absolute equilibrium dissociation constant",
                f"Table 1, {temp} °C, {mat}, week {2 * j}",
            )


def emit(name, rows, write):
    buf = io.StringIO()
    w = csv.DictWriter(buf, list(rows[0]), lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
    path = HOME / (name + ".csv")
    if write and not path.exists():
        path.write_bytes(buf.getvalue().encode())
    assert path.read_bytes() == buf.getvalue().encode(), name


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--write", action="store_true")
    opts = parser.parse_args()
    handling()
    oxidation()
    accelerated()
    assert len({r["arm_id"] for r in arms}) == len(arms)
    assert {r["arm_id"] for r in arms} == {r["arm_id"] for r in values}
    reviews = list(csv.DictReader((HOME / "review.csv").open()))
    assert len(reviews) == 34 and {r["pmcid"] for r in reviews} == set(PAPERS)
    assert all(all(r.values()) for r in reviews)
    assert {r["pmcid"] for r in reviews if r["decision"] == "extracted"} == {
        r["pmcid"] for r in arms
    }
    for pm in PAPERS:
        parse(pm)
    assert len(arms) == 79 and len(values) == 285
    assert len({(v["arm_id"], v["endpoint"], v["site"]) for v in values}) == len(values)
    assert Counter(r["decision"] for r in reviews) == dict(extracted=6, candidate=18, context=10)
    assert Counter(v["domain"] for v in values) == dict(
        chemical=142, function=78, physical=50, composition=15
    )
    treatment = [r for r in arms if r["condition"] == "accelerated" and r["role"] == "treated"]
    assert len(treatment) == 14
    for r in treatment:
        assert {v["domain"] for v in values if v["arm_id"] == r["arm_id"]} == {
            "chemical",
            "function",
            "physical",
        }
    print(len(arms), len(values), Counter(r["domain"] for r in values))
    emit("arms", arms, opts.write)
    emit("readouts", values, opts.write)
