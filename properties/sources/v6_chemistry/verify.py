"""Build or verify the archived article-level transcriptions. Standard library only."""

import argparse
import csv
import hashlib
import io
import json
import re
from collections import Counter
from pathlib import Path
from xml.etree import ElementTree as ET

HERE = Path(__file__).resolve().parent
SRC = HERE.parents[2] / "outputs/properties/v6/special/chemistry"


def restore_missing():
    """Restore only absent originals, after matching the pinned checksum."""
    from urllib.request import urlopen

    SRC.mkdir(parents=True, exist_ok=True)
    with (HERE / "assets.tsv").open() as f:
        for row in csv.DictReader(f, delimiter="\t"):
            file = row["filename"]
            if Path(file).name != file:
                raise ValueError(file)
            dest = SRC / file
            if dest.exists():
                continue
            shared = SRC.parents[1] / "documents/20261218/open" / row["pmcid"] / file
            if shared.is_file():
                data = shared.read_bytes()
            else:
                url = f"https://pmc-oa-opendata.s3.amazonaws.com/{row['pmcid']}.1/{file}"
                if row["archive_url"] != url:
                    raise ValueError(file)
                with urlopen(url, timeout=70) as response:
                    data = response.read(int(row["bytes"]) + 1)
            if hashlib.sha256(data).hexdigest() != row["sha256"]:
                raise ValueError(f"Checksum mismatch: {file}")
            with dest.open("xb") as output:
                output.write(data)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Do not use Python -O for verification")
    parser = argparse.ArgumentParser()
    parser.add_argument("--restore", action="store_true")
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    if args.restore:
        restore_missing()


panels, excluded = [], []


def text(x):
    return " ".join("".join(x.itertext()).split())


def article(n):
    root = ET.parse(SRC / f"PMC{n}.1.xml")
    doi = text(root.find('.//article-id[@pub-id-type="doi"]')).lower()
    tables = [
        [[text(c) for c in r] for r in u.findall(".//tr")] for u in root.findall(".//table-wrap")
    ]
    return doi, tables, [text(p) for p in root.findall(".//body//p")]


def read(method, endpoint, site, value, denominator, locator, unit="%"):
    raw = str(value)
    mag = re.match(r"[<>]?\s*([-+]?\d+(?:\.\d+)?(?:[Ee][-+]?\d+)?)", raw.replace("–", "-"))
    assert mag and (mag.end() == len(raw) or raw[mag.end() :].startswith(" (")), raw
    return dict(
        method=method,
        endpoint=endpoint,
        site=site,
        raw_value=raw,
        magnitude=float(mag[1]),
        relation=raw[0] if raw[0] in "<>" else "=",
        unit=unit,
        denominator=denominator,
        locator=locator,
    )


def add(material, arm, linkage, cond, treatment, chem, func, loc, note, role, quality):
    ph, temperature_c, duration_h = cond
    row = dict(
        study_id=doi,
        pmcid=f"PMC{num}",
        material=material,
        arm=arm,
        linkage=linkage,
        ph=ph,
        temperature_c=temperature_c,
        duration_h=duration_h,
        treatment=treatment,
        chemistry_json=encode(chem),
        function_json=encode(func),
        source_locator=loc,
        match_note=note,
        source_url=f"https://pmc.ncbi.nlm.nih.gov/articles/PMC{num}/",
        role=role,
        quality=quality,
    )
    (panels if chem and func else excluded).append(row)


def encode(arr):
    return json.dumps(arr, ensure_ascii=False, separators=(",", ":"))


def peptide(t, col, stop, loc):
    values = []
    for row in t[1:stop]:
        tag, val = row[0], row[col]
        if not val or val in ("n.d.", "1.90.0"):
            continue
        for key, endpoint in (
            ("-deamid-", "deamidation"),
            ("-Met-ox-", "oxidation"),
            ("-Lys-glycated-", "glycation"),
            ("-Asu-", "succinimide"),
            ("-iso-Asp-", "isoAsp"),
        ):
            if key in tag:
                denominator = (
                    "sum area of two non-glycated cleavage products"
                    if endpoint == "glycation"
                    else "modified and unmodified peptide signals"
                )
                values.append(read("UPLC-MS", endpoint, tag, val, denominator, f"{loc}, {tag}"))
    return values


blank = ("", "", "")
num = 3984323
doi, tables, paragraphs = article(num)
assert doi == "10.4161/mabs.27876"
for k, t in enumerate(tables, 1):
    stop = next(i for i, row in enumerate(t) if row[0] == "CEC")
    target = next(row for row in t if row[0] == "% Target Binding")
    for j, arm in enumerate(t[0][1:], 1):
        loc = f"Table {k}, {arm}"
        note = "原文同列汇总，未给跨方法重复测量配对键。各表 RM 单列保留，不当作独立生物重复。"
        link, role, qc = "same_arm", "treated", "reported"
        cond = blank
        if j == 1:
            role = "reference"
            cond = ("", -80, "")
        elif "CEC" in arm:
            link, role = "same_fraction", "fraction"
            note += "分离峰无可核对的处理时点。"
            if k == 2 and j == 6:
                note += "原表 HC-Met-ox-252 数字 1.90.0 异常，略去该格。"
        elif k == 1:
            cond = (5.5, 40 if "40" in arm else 25, "")
            note += "原文 1 个月，未换算成小时。Met 组为 10 mmol/L。"
        elif k == 2:
            cond = (int(arm[-1]), "", 24 * int(arm[0]))
            qc = "temperature_conflict"
            note += "表头 25 °C，方法 37 °C，温度置空。"
        elif k in (3, 4):
            cond = ("", 25, 24)
            if j == 2:
                role = "vehicle_control"
        else:
            cond = ("", 25, 24 * int(arm[0]))
            if j == 2:
                role = "vehicle_control"
            qc = "function_not_assayed"
            note += "表 5 的 SPR 为 n.a.，不填 0。表中 2 d 与方法取样日不符，保留表头。"
        chem = peptide(t, j, stop, loc)
        func = (
            []
            if target[j] == "n.a."
            else [
                read(
                    "SPR",
                    "relative_target_binding",
                    "",
                    target[j],
                    "RM response = 100%",
                    loc + ", % Target Binding",
                )
            ]
        )
        add("mAb2", f"T{k} {arm}", link, cond, arm, chem, func, loc, note, role, qc)

num = 4622615
doi, tables, paragraphs = article(num)
t = tables[2]
assert t[32][0] == "% FcRn binding" and "mAb2" in paragraphs[43]
for j, arm in enumerate(t[1][1:], 1):
    loc = f"Table 3, {arm}"
    chem = peptide(t, j, 23, loc)
    func = [
        read(
            "SPR",
            "relative_FcRn_binding",
            "",
            t[32][j],
            "reference response = 100%",
            loc + ", % FcRn binding",
        )
    ]
    add(
        "mAb3",
        arm,
        "same_arm",
        (6, 25, 24) if j > 1 else (6, "", ""),
        arm,
        chem,
        func,
        loc,
        "表 3 同列和结果段均为 mAb3，方法 SPR 段写 mAb2，待核。"
        "表注 n=3，无逐次对应，未检出格不录入。0% 对照暴露时长未确认。",
        "treated" if j > 1 else "reference",
        "material_text_conflict",
    )

num = 4622569
doi, tables, paragraphs = article(num)
t = tables[0]
assert all(s in paragraphs[41] for s in ("decrease of 21%", "6% improvement", "33% and 67%"))
for j, delta in enumerate([None, -21, 6, -33, -67], 2):
    arm, a, b = t[j][:3]
    loc = f"Table 1, {arm}"
    chem = [
        read("LC-MS", "oxidation", site, v, "relative to unmodified peptide", loc)
        for site, v in [("Met252", a), ("Met428", b)]
    ]
    func = (
        []
        if delta is None
        else [
            read(
                "SPR",
                "change_in_FcRn_RU_max",
                "",
                delta,
                "percentage change from untreated mAb1 RU max",
                "Fig. 7A, Results paragraph preceding figure",
            )
        ]
    )
    add(
        "mAb1",
        arm,
        "same_fraction" if j > 3 else "same_arm",
        ("", "", 18) if j > 2 else blank,
        "0.01% H2O2" if j > 2 else "untreated",
        chem,
        func,
        loc + " + Fig. 7A Results",
        "按原文样品名对齐。结合变化量按正文方向带符号，未设基线 100，未配对重复。"
        "分离峰继承母液处理时长。",
        "reference" if j == 2 else "treated" if j == 3 else "fraction",
        "baseline_only" if j == 2 else "reported_change",
    )

num = 10660493
doi, tables, paragraphs = article(num)
assert "102% RP" in paragraphs[25] and "18% RP" in paragraphs[25]
for j, rp in enumerate([None, 102, 18, None], 2):
    arm, a, b = tables[0][j]
    loc = f"Table 1, {arm}"
    chem = [
        read("peptide mapping", "deamidation", site, v, "site-specific peptide abundance", loc)
        for site, v in [("N102", a), ("N389,N394", b)]
    ]
    func = (
        []
        if rp is None
        else [
            read(
                "cell binding 4PL",
                "relative_antigen_binding",
                "",
                rp,
                "100 × EC50(reference standard) / EC50(sample)",
                "Fig. 3B and corresponding Results",
            )
        ]
    )
    add(
        "ADC-A",
        arm,
        "same_fraction" if j > 2 else "unpaired",
        blank,
        "unstressed CEX study",
        chem,
        func,
        loc + " + Fig. 3B Results",
        "未应激材料按峰名对齐，未给跨方法重复配对。"
        "DS 不是相对效价参照样。前峰 2 拟合无可靠数值。仅收结合读数。",
        "starting_material" if j == 2 else "fraction",
        "starting_material_unmatched" if j == 2 else "fit_failed" if j == 5 else "reported",
    )


num = 11906491
doi, tables, paragraphs = article(num)
s = HERE / "supplement.tsv"
assert (
    hashlib.sha256(s.read_bytes()).hexdigest()
    == "c4a2ce55d6a01409392c40f2a0ad5ac13c1ab2b573048af32f0ad26fa058271c"
)
with s.open() as f:
    supp = {
        (r["table"], r["material"], r["arm"]): r["values_pct"].split()
        for r in csv.DictReader(f, delimiter="\t")
    }
assert len(supp) == 44
proxy = []
sites = [
    "HC M106",
    "HC M254",
    "HC W279",
    "HC M430",
    "LC N137",
    "HC N317",
    "HC N386 or N391",
    "HC N436",
]


def functional(vals, loc, seap=True, tf=True):
    out = []
    for use, method, denom in [
        (seap, "SEAP RGA", "internal reference standard"),
        (tf, "TF-1", "reference standard"),
    ]:
        if use:
            out.append(read(method, "relative_potency", "", vals.pop(0).rstrip("a"), denom, loc))
    return out


for k, sup, page, mode, start in [(3, "3", 9, "CpB/IEC", 3), (4, "7", 13, "HIC", 2)]:
    for row in tables[k][1:]:
        if len(row) == 5:
            fraction = row[0]
        material, bind, pot, kd = row[-4:]
        loc = f"Table {k}, {material}, {fraction}"
        cloc = f"Supplementary Table {sup} p.{page}, {material}, {fraction}"
        values = supp[sup, material, fraction][start:-1]
        assert len(values) == len(sites)
        chem = [
            read(
                "LC-MS/MS",
                "oxidation" if i < 4 else "deamidation",
                site,
                v,
                "site-specific PTM %, integration formula not given",
                cloc,
            )
            for i, (site, v) in enumerate(zip(sites, values, strict=False))
        ]
        func = [
            read("ELISA", "relative_sIL-6R_binding", "", bind, "reference standard", loc),
            read("BLI or SPR", "FcRn_KD", "", kd, "absolute dissociation constant", loc, "M"),
        ]
        func.extend(functional([pot], loc, k == 3, k == 4))
        pre = fraction == "Pre-collection"
        add(
            material,
            mode + " " + fraction,
            "same_arm" if pre else "same_fraction",
            blank,
            mode + " " + fraction,
            chem,
            func,
            loc + " + " + cloc,
            "按分离方法、材料与组分名跨表匹配，未给跨方法重复配对。分离前样与主峰分开保留。",
            "pre_collection" if pre else "fraction",
            "reported",
        )

for row in tables[6][1:]:
    if len(row) == 5:
        material = row[0]
    day, seap, tf, relative = row[-4:]
    loc = f"Table 6, {material}, day {day}"
    cloc = f"Supplementary Table 12 p.18, {material}, day {day}"
    values = supp["12", material, day]
    assert len(values) == 6 and abs(sum(map(float, values[3:])) - 100) < 0.02
    chem = [
        read("IEC-HPLC", "charge_profile_proxy", site, v, "chromatogram total", cloc)
        for site, v in zip(["acidic peaks", "main peak", "basic peaks"], values[3:], strict=False)
    ]
    func = functional([seap, tf], loc)
    func.append(
        read(
            "BLI or SPR",
            "relative_FcRn_affinity",
            "",
            relative,
            "relative %, exact reference unspecified in Table 6",
            loc,
        )
    )
    add(
        material,
        f"forced deamidation day {day}",
        "same_arm_proxy",
        (9, 37, 24 * int(day)),
        "forced deamidation",
        chem,
        func,
        loc + " + " + cloc,
        "同材料同天，未给跨方法重复配对。只测电荷峰比例，不能由此推算脱酰胺率。",
        "treated" if day != "0" else "reference",
        "charge_profile_only",
    )
    proxy.append(panels.pop())

ambig = "补表 10 未标时点，正文表 5 有第 1、2 天，无法按材料和时间对齐，单列。"
for (tab, material, dose), vals in supp.items():
    if tab != "10":
        continue
    arm = f"H2O2 {dose}%"
    loc = f"Supplementary Table 10 p.16, {material}, {arm}"
    chem = [
        read(
            "LC-MS", "oxidation", site, v, "site-specific PTM %, integration formula not given", loc
        )
        for site, v in zip(["HC M70"] + sites[:4], vals, strict=False)
    ]
    add(
        material,
        arm,
        "unpaired",
        ("", 25, ""),
        arm,
        chem,
        [],
        loc,
        ambig,
        "treated" if dose != "0" else "vehicle_control",
        "timepoint_unknown",
    )
for row in tables[5][1:]:
    if len(row) == 6:
        material = row[0]
    if len(row) >= 5:
        dose = row[-5]
    day, seap, tf, relative = row[-4:]
    arm = f"H2O2 {dose}% day {day}"
    loc = f"Table 5, {material}, {arm}"
    func = functional([seap, tf], loc)
    func.append(
        read(
            "BLI or SPR",
            "relative_FcRn_affinity",
            "",
            relative,
            "relative %, exact reference unspecified in Table 5",
            loc,
        )
    )
    add(
        material,
        arm,
        "unpaired",
        ("", 25, 24 * int(day)),
        arm,
        [],
        func,
        loc,
        ambig + "数值后缀 a 是超出质量范围的脚注。",
        "treated",
        "chemistry_time_unknown",
    )


num = 3048405
doi, tables, paragraphs = article(num)
assert doi == "10.1371/journal.pone.0017708"
t = tables[0]
for j, row in enumerate(t[1:], 1):
    arm = row[0]
    loc = f"Table 1, {arm}"
    chem = [
        read(
            "peptide LC-MS",
            "oxidation",
            site,
            val,
            "oxidized product and parent peptide signals",
            loc,
        )
        for site, val in zip(t[0][1:5], row[1:5], strict=False)
    ]
    func = (
        []
        if row[-1] == "n.d."
        else [
            read(
                "SPR CFCA",
                "relative_target_binding",
                "",
                row[-1],
                "active amount of untreated sample = 100%",
                loc,
            )
        ]
    )
    if j == 1:
        cond, role = blank, "reference"
    elif j in (2, 3):
        cond, role = ("", 4 if j == 2 else 35, ""), "treated"
    else:
        cond = (5, "", 24 if j < 11 else 168)
        role = "vehicle_control" if arm.startswith("Control") else "treated"
    add(
        "recombinant IgG1",
        arm,
        "same_arm" if func else "unpaired",
        cond,
        arm,
        chem,
        func,
        loc,
        "表 1 同行，± 为标准差，无逐次对应。氧化及相应对照为室温，未换算为数值。"
        "Trp-32 的两种质量增量单列。7 d 过程对照未测结合，不能借用 24 h 对照。",
        role,
        "reported" if func else "function_not_determined",
    )

num = 3260267
doi, tables, paragraphs = article(num)
assert doi == "10.1371/journal.pone.0030295"
for k, material in [(2, "HER2"), (3, "Mab1")]:
    t = tables[k - 1]
    assert t[-1][0] == "% Target Binding"
    if k == 3:
        assert t[10][0] == t[22][0] == "HC-Asu-99/101"
        assert t[12][0] == "(LysC digestion)" and t[24][0] == "(Trypsin digestion)"
    for j, arm in enumerate(t[0][1:], 1):
        loc = f"Table {k}, {arm}"
        chem = []
        for i in range(1, 17 if k == 2 else 29):
            tag, val = t[i][0], t[i][j]
            if not val or val == "n.q.":
                continue
            endpoint = dict(Asu="succinimide", Asp="Asp", isoAsp="isoAsp", deamid="deamidation")[
                tag.split("-")[1]
            ]
            enzyme = "trypsin" if k == 3 and 14 <= i <= 23 else "LysC"
            chem.append(
                read(
                    f"UPLC-MS B {enzyme}",
                    endpoint,
                    tag,
                    val,
                    "peptide-specific ion current",
                    f"{loc}, {tag}, {enzyme}",
                )
            )
        func = [
            read(
                "SPR CFCA",
                "relative_target_binding",
                "",
                t[-1][j],
                "active amount of non-stressed sample = 100%",
                loc,
            )
        ]
        cond = (
            (6, "", "")
            if j == 1
            else (6, 25 if "25" in arm else 40, 168 if arm.startswith("7 d") else "")
        )
        formulation = "25 mg/mL，60 mM His-HCl" if k == 2 else "10 mg/mL，20 mM His-HCl"
        add(
            material,
            arm,
            "same_arm",
            cond,
            arm,
            chem,
            func,
            loc,
            formulation + "。表内同列，肽图 n=2 均值±标准差，不具逐次配对。M 表示月，不折算小时。"
            "RM 表头 80°C 未核实正负，留空。组内目标各异，按各自非应激参照归一。",
            "reference" if j == 1 else "treated",
            "reported" if j > 1 else "reference_temperature_unclear",
        )


def assets():
    import zipfile

    rows = []
    for n in (3048405, 3260267, 3984323, 4622569, 4622615, 10660493, 11906491, 13509498):
        src = f"PMC{n}.1"
        root = ET.parse(SRC / f"{src}.xml")
        doi = text(root.find('.//article-id[@pub-id-type="doi"]')).lower()
        author = text(root.find(".//contrib-group/contrib/name/surname"))
        license_url = re.match(
            r"https://creativecommons.org/licenses/[a-z-]+/[0-9.]+/", text(root.find(".//license"))
        )[0]
        assert license_url.startswith("https://creativecommons.org/licenses/")
        media = [m.attrib["{http://www.w3.org/1999/xlink}href"] for m in root.findall(".//media")]
        for file in [f"{src}.xml"] + media:
            f = SRC / file
            payload = f.read_bytes()
            if f.suffix in {".docx", ".zip"}:
                with zipfile.ZipFile(f) as z:
                    assert z.testzip() is None
            elif f.suffix == ".pdf":
                assert payload.startswith(b"%PDF") and b"%%EOF" in payload[-2048:]
            elif f.suffix == ".tif":
                assert payload[:4] in (b"II*\0", b"MM\0*")
            else:
                assert f.suffix == ".xml"
            rows.append(
                dict(
                    pmcid=f"PMC{n}",
                    doi=doi,
                    first_author=author,
                    kind="article" if f.suffix == ".xml" else "supplement",
                    filename=f.name,
                    archive_url=f"https://pmc-oa-opendata.s3.amazonaws.com/{src}/{file}",
                    article_license=license_url,
                    bytes=len(payload),
                    sha256=hashlib.sha256(payload).hexdigest(),
                )
            )
    return rows


def audit():
    assert Counter(r["role"] for r in panels) == {
        "treated": 32,
        "fraction": 27,
        "reference": 9,
        "pre_collection": 4,
        "vehicle_control": 3,
    }
    assert len(proxy) == 10 and len(excluded) == 46
    assert all("proxy" in r["linkage"] for r in proxy)
    assert all(
        not json.loads(r["chemistry_json"]) or not json.loads(r["function_json"]) for r in excluded
    )
    assert all(json.loads(r["chemistry_json"]) and json.loads(r["function_json"]) for r in panels)
    assert len(set((r["study_id"], r["material"]) for r in panels)) == 9
    assert sum(len(json.loads(r["chemistry_json"])) for r in panels) == 666
    assert sum(len(json.loads(r["function_json"])) for r in panels) == 119
    reported = [r for r in panels if r["role"] == "treated" and r["quality"] == "reported"]
    assert len(reported) == 23 and len(set(r["study_id"] for r in reported)) == 3
    assert sum(all(str(r[c]) for c in ("ph", "temperature_c", "duration_h")) for r in reported) == 2
    for mat, expected in [("HER2", [93, 89, 90, 79, 59]), ("Mab1", [90, 83, 85, 53, 22])]:
        assert [
            json.loads(r["function_json"])[0]["magnitude"] for r in reported if r["material"] == mat
        ] == expected


def serialize(rows):
    f = io.StringIO()
    w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
    return f.getvalue().encode()


if __name__ == "__main__":
    audit()
    archive = assets()
    assert len(archive) == 14
    manifest = HERE / "assets.tsv"
    if args.write and not manifest.exists():
        manifest.write_bytes(serialize(archive))
    assert manifest.read_bytes() == serialize(archive), manifest
    assert len(set((r["study_id"], r["material"], r["arm"]) for r in panels)) == len(panels)
    for name, rows in [("panels", panels), ("unmatched", excluded), ("proxy", proxy)]:
        path = HERE / (name + ".tsv")
        if args.write:
            path.write_bytes(serialize(rows))
        assert path.read_bytes() == serialize(rows), path
        print(name, len(rows), Counter(r["pmcid"] for r in rows), Counter(r["role"] for r in rows))
