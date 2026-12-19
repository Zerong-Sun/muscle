"""Source keyed retrospective measurements. Run with v6 cache/env Python."""

import csv
import hashlib
import io
import re
import zipfile
from pathlib import Path
from xml.etree import ElementTree as ET

import pymupdf

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
SRC = HERE.parent / "v6_literature"
ORIGIN = ROOT / "outputs/properties/v6/documents/20261218/open"


def rows(f):
    with f.open(encoding="utf-8") as fp:
        return list(csv.DictReader(fp))


PAPERS = {
    x["pmcid"]: x
    for x in rows(SRC / "papers.csv")
    if x["topic"] in ["formulation", "ph_tm"]
    and x["review_status"] == "indexed"
    and x["partition"] == "open"
}
assert len(PAPERS) == 42
ASSETS = {
    (r["pmcid"], r["filename"]): r for r in rows(SRC / "documents.csv") if r["pmcid"] in PAPERS
}


def source(pm, ext):
    files = [item for (p, name), item in ASSETS.items() if pm == p and name.lower().endswith(ext)]
    (f,) = files
    path = ORIGIN / pm / f["filename"]
    assert hashlib.sha256(path.read_bytes()).hexdigest() == f["sha256"]
    return path


def tx(n):
    return " ".join("".join(n.itertext()).split()) if n is not None else ""


def tables(pm):
    d = ET.parse(source(pm, ".xml"))
    return [[[tx(c) for c in tr] for tr in t.findall(".//tr")] for t in d.findall(".//table-wrap")]


def doc_tables(pm):
    with zipfile.ZipFile(source(pm, ".docx")) as z:
        root = ET.fromstring(z.read("word/document.xml"))
        return [
            [[tx(c) for c in tr.findall("./{*}tc")] for tr in t.findall("./{*}tr")]
            for t in root.findall(".//{*}tbl")
        ]


def pdf_text(pm):
    with pymupdf.open(source(pm, ".pdf")) as doc:
        return [" ".join(p.get_text().split()) for p in doc]


def emit(name, records):
    out = io.StringIO()
    w = csv.DictWriter(out, fieldnames=list(records[0]), lineterminator="\n")
    w.writeheader()
    w.writerows(records)
    path = HERE / name
    data = out.getvalue().encode("utf8")
    if path.exists() and path.read_bytes() != data:
        raise ValueError(f"Unexpected change in {name}. Save a separate snapshot.")
    if not path.exists():
        path.write_bytes(data)
    print(name, len(records))


def ph_panels():
    pm = "PMC12407640"
    _, pi, sec, _ = tables(pm)
    _, kd, tm = doc_tables(pm)
    assert len(tm) == len(kd) == len(sec) == 17 and len(pi) == 16
    assert kd[1][1:] == tm[1][1:5] == tm[1][5:]
    assert "Monomer" in sec[1][1] and "3.5" in sec[0][2] and "11.0" in sec[0][3]
    assert tm[0][1:] == ["Tonset [°C]", "Tm1 [°C]"]
    thermo, recovery = [], []
    for n, (a, b, c, d) in enumerate(zip(pi[1:], sec[2:], kd[2:], tm[2:], strict=True), 3):
        assert a[0] == c[0] == d[0] and re.sub(r"[ab]\)$", "", a[0]) == b[0]
        material = b[0]
        fab = re.search(r"Fab([HML])", material)
        vhh = re.search(r"VHH([HML])", material)
        common = dict(pmcid=pm, material=material)
        extra = dict(fab=fab[1] if fab else "", vhh=vhh[1] if vhh else "", pi_raw=a[1])
        terms = dict(pi=float(a[1].split()[0]), format=re.sub(r"[HML](?=-|$)", "", material))
        for j, setting in enumerate(kd[1][1:], 1):
            buffer, ph = setting.split(" pH ")
            kd0, tm0, ton = c[j], d[j + 4], d[j]
            assert (tm0 == "n.a.") == (ton == "n.a.")
            thermo.append(
                dict(
                    **common,
                    ph=ph,
                    buffer=buffer,
                    tm1_c="" if tm0 == "n.a." else float(tm0),
                    tonset_c="" if ton == "n.a." else float(ton),
                    kd_ml_g="" if kd0 == "n.a." else float(kd0),
                    **terms,
                    quality="missing_all"
                    if tm0 == "n.a."
                    else "missing_kd"
                    if kd0 == "n.a."
                    else "reported",
                    locator=(
                        f"DOCX S2 row {n} col {j + 1}, S3 row {n} "
                        f"cols {j + 1}/{j + 5}, Table 2 row {n - 1}"
                    ),
                    **extra,
                )
            )
        for ph, buffer, j in [(3.5, "Tris-Acetate 55 mM", 2), (11.0, "Glycine 125 mM", 5)]:
            pre, rec, post, delta = b[1], b[j], b[j + 1], b[j + 2].replace("−", "-")
            quality = "insufficient_recovery" if post == "n.a." else "reported"
            if post != "n.a.":
                if abs(float(post) - float(pre) - float(delta)) > 0.01:
                    quality = "delta_rounding"
            if float(rec) > 100:
                quality = "recovery_gt_100"
            recovery.append(
                dict(
                    **common,
                    ph=ph,
                    buffer=buffer,
                    pre_monomer_pct=pre,
                    recovery_pct=rec,
                    post_monomer_pct="" if post == "n.a." else post,
                    delta_reported_pp="" if delta == "n.a." else delta,
                    **terms,
                    quality=quality,
                    locator=f"Table 3 row {n} cols 2/{j + 1}-{j + 3}, Table 2 row {n - 1}",
                    **extra,
                )
            )
    assert len(thermo) == 60 and sum(x["tm1_c"] != "" for x in thermo) == 58
    assert sum(x["kd_ml_g"] != "" for x in thermo) == 56
    assert len(recovery) == 30 and sum(x["post_monomer_pct"] != "" for x in recovery) == 28
    emit("ph_thermal.csv", thermo)
    emit("ph_sec.csv", recovery)


def light():
    from itertools import product

    pm = "PMC12505263"
    text = pdf_text(pm)
    assert text[1].startswith("Table S1.") and "Monomer Loss (%) Zav PdI" in text[1]
    records = []
    for p in [2, 3]:
        pattern = (
            r"(\d+) (\d+) (No Light|BLUE|GREEN|AMBER|RED) ([01]) ([01]) ([.\d]+) ([.\d]+) ([.\d]+)"
        )
        for run, temp, led, tw, oil, loss, zav, pdi in re.findall(pattern, text[p - 1]):
            assert int(run) == len(records) + 1
            assert 0 <= float(loss) <= 100 and 0 <= float(pdi) <= 1 and float(zav) > 0
            records.append(
                dict(
                    pmcid=pm,
                    material="A33 Fab",
                    run=run,
                    temperature_c=temp,
                    light=led,
                    tween80=tw,
                    silicone_oil=oil,
                    monomer_loss_pct=loss,
                    zav_nm=zav,
                    pdi=pdi,
                    ph=7.5,
                    buffer="200 mM phosphate",
                    duration_h=72,
                    protein_mg_ml=10,
                    agitation_rpm=600,
                    quality="single_summary_per_run",
                    denominator="SEC-HPLC reference control",
                    locator=f"Table S1 p{p} run {run}",
                )
            )
    grid = {
        (int(x["temperature_c"]), x["light"], int(x["tween80"]), int(x["silicone_oil"]))
        for x in records
    }
    assert len(records) == 100 and grid == set(
        product([4, 10, 21, 30, 45], ["No Light", "BLUE", "GREEN", "AMBER", "RED"], [0, 1], [0, 1])
    )
    emit("light.csv", records)


def readouts():
    data = []

    def add(
        pm,
        material,
        arm,
        endpoint,
        method,
        raw,
        unit,
        locator,
        *,
        channel="physical",
        denominator="not_ratio",
        linkage="same_arm",
        quality="reported",
        ph="",
        temp="",
        hours="",
    ):
        if raw in ["ND", "n.d", "n.d.", "n.q.", "-", "/", ""]:
            value = ""
            quality = {
                "ND": "not_detected",
                "n.d": "not_determined",
                "n.d.": "not_detected",
                "n.q.": "not_quantified",
                "-": "not_detected",
            }.get(raw, "unreported")
        elif unit == "ordinal":
            value = ""
            quality = "qualitative"
        else:
            parsed = re.match(r"^[-+]?\d+(?:\.\d+)?", raw.replace("−", "-").replace("–", "-"))
            if not parsed:
                raise ValueError((pm, raw))
            value = float(parsed[0])
        if unit == "ordinal":
            quality = "qualitative"
        data.append(
            dict(
                pmcid=pm,
                material=material,
                arm=arm,
                ph=ph,
                temperature_c=temp,
                duration_h=hours,
                channel=channel,
                endpoint=endpoint,
                method=method,
                raw_value=raw,
                value=value,
                unit=unit,
                denominator=denominator,
                locator=locator,
                linkage=linkage,
                quality=quality,
            )
        )

    pm = "PMC8811765"
    stress, _, chem, fun = tables(pm)
    sec = pdf_text(pm)[1].split("Table S1:")[1]
    settings = [
        ("", "", ""),
        ("", 40, 672),
        (7.4, 37, 336),
        (4.0, 25, 120),
        (9.0, 37, 168),
        (9.0, 25, 168),
        ("", 25, 18),
        ("", 37, 168),
    ]
    for j, (st, func, (ph, temp, hours)) in enumerate(
        zip(stress[1:], fun[1:], settings, strict=True)
    ):
        arm = st[0]
        assert arm == func[0] == chem[1][j + 1]
        meta = dict(ph=ph, temp=temp, hours=hours)
        for i, r in enumerate(chem[2:], 3):
            assert len(r) in [9, 10]
            add(
                pm,
                "bsAb1",
                arm,
                r[-9],
                "tryptic LC-MS/MS",
                r[-8 + j],
                "%",
                f"Table 3 row {i} / {arm}",
                channel="chemical",
                denominator="modified + unmodified peptide peaks",
                **meta,
            )
        for k in (1, 2):
            add(
                pm,
                "bsAb1",
                arm,
                f"target_{k}_neutralization",
                "cell-based potency",
                func[k],
                "%",
                f"Table 4 row {j + 2} col {k + 1}",
                channel="function",
                denominator="starting material = 100%",
                **meta,
            )
        match = re.search(
            re.escape(arm) + r" (n\.d\.|[.0-9]+) ([.0-9]+) ([.0-9]+) ([.0-9]+) ([.0-9]+)", sec, re.I
        )
        assert match
        assert abs(100 - sum(float(x) for x in match.groups() if x != "n.d.")) < 0.22
        for col, val in zip(
            ["HMW2", "HMW1", "Main Peak", "LMW1", "LMW2"], match.groups(), strict=True
        ):
            add(
                pm,
                "bsAb1",
                arm,
                col,
                "SEC-UV",
                val,
                "%",
                f"Table S1 p2 / {arm} / {col}",
                denominator="integrated SEC area",
                **meta,
            )
    pm = "PMC6380427"
    gly, _, eff, thermal = tables(pm)
    for j, r in enumerate(gly[2:], 3):
        for k, raw in enumerate(r[1:], 1):
            # Two positional isomers share the formatted column heading. Retain column identity.
            label = gly[1][k] + (f"_column_{k + 1}" if k in (4, 5) else "")
            add(
                pm,
                r[0],
                "IgG1 glycoform",
                label,
                "2-AB HILIC",
                raw,
                "%",
                f"Table 1 row {j} col {k + 1}",
                channel="chemical",
                denominator="relative glycan peak abundance",
                linkage="same_glycoform",
            )
    for j, (f, t) in enumerate(zip(eff[2:], thermal[2:], strict=True), 3):
        assert f[0] == t[0]
        add(
            pm,
            f[0],
            "IgG1 glycoform",
            "EC50",
            "ADCC reporter",
            f[1],
            "ng/mL",
            f"Table 3 row {j} col 2",
            channel="function",
            linkage="same_glycoform",
        )
        for k, (end, meth) in enumerate(
            [
                ("Tm_CH2", "DSC"),
                ("Tm_Fab", "DSC"),
                ("Tm_CH3", "DSC"),
                ("Tagg", "SLS"),
                ("Tm_FS", "fluorescence"),
            ],
            1,
        ):
            add(
                pm,
                t[0],
                "IgG1 glycoform",
                end,
                meth,
                t[k],
                "°C",
                f"Table 4 row {j} col {k + 1}",
                linkage="same_glycoform",
            )
    pm = "PMC10155210"
    for i, r in enumerate(tables(pm)[0][2:], 3):
        for k, end, meth, u, temp in [
            (1, "Tm", "intrinsic fluorescence", "°C", ""),
            (6, "kobs", "SEC-HPLC fit", "1/min", 65),
        ]:
            add(
                pm,
                "A33 Fab",
                f"{r[0]} mg/mL",
                end,
                meth,
                r[k],
                u,
                f"Table 1 row {i} col {k + 1}",
                ph=4,
                temp=temp,
                linkage="same_concentration",
            )
    pm = "PMC11539065"
    for i, r in enumerate(tables(pm)[0][1:], 2):
        if r[0]:
            excipient = r[0]
        for k in range(2, 6):
            if not r[k]:
                continue
            ph = 7 if k < 4 else 4.5
            rate = k % 2
            add(
                pm,
                "A33 Fab C226S",
                f"{excipient} {r[1]} mg/mL pH {ph}",
                "ln_v" if rate else "Tm",
                "initial aggregation rate fit" if rate else "intrinsic fluorescence",
                r[k],
                "ln(%/day)" if rate else "°C",
                f"Table 1 row {i} col {k + 1}",
                ph=ph,
                temp=65 if rate else "",
                linkage="same_formulation",
                quality="check_prior_source" if k < 4 else "reported",
            )
    pm = "PMC12446506"
    _, secuk, dl, other = tables(pm)
    for i, (a, b) in enumerate(zip(secuk[1:], dl[1:], strict=True), 2):
        assert a[0].replace(" ", "") == b[0].replace(" ", "")
        for j, endpoint in enumerate(["Tm1", "Tm2", "Tonset", "Tagg266", "Tagg473"], 1):
            add(
                pm,
                "Secukinumab",
                a[0],
                endpoint,
                "UNcle-IPF" if j <= 3 else "UNcle",
                a[j],
                "°C",
                f"Table 2 row {i} col {j + 1}",
                linkage="same_formulation",
            )
        for j, endpoint in enumerate(["Z-Ave rh", "PDI"], 1):
            add(
                pm,
                "Secukinumab",
                a[0],
                endpoint,
                "DLS",
                b[j],
                "nm" if j == 1 else "dimensionless",
                f"Table 3 row {i} col {j + 1}",
                linkage="same_formulation",
            )
    for j in range(1, 7):
        for i, endpoint in enumerate(["Tm1", "Tm2", "Tonset", "Tagg266", "Tagg473"], 2):
            add(
                pm,
                other[0][1 if j <= 3 else 2],
                other[1][j],
                endpoint,
                "UNcle-IPF" if i <= 4 else "UNcle",
                other[i][j],
                "°C",
                f"Table 4 row {i + 1} col {j + 1}",
                linkage="same_formulation",
            )
    pm = "PMC12567146"
    for i, r in enumerate(tables(pm)[0][5:], 6):
        # pH is a measured result, not treatment pH.
        arm = r[0]
        for k, end in enumerate(["monomer", "aggregate", "fragment", "measured_pH"], 2):
            add(
                pm,
                "Tislelizumab",
                arm,
                end,
                "SEC" if k < 5 else "USP 791",
                r[k],
                "%" if k < 5 else "pH",
                f"Table 1 row {i} col {k + 1}",
                denominator="SEC distribution" if k < 5 else "not_ratio",
                temp=arm.split()[0] if "°C" in arm else "",
                hours=24 if arm.endswith(" 4") else "",
            )
        if r[8]:
            for j, v in enumerate(r[8].split("/"), 1):
                add(
                    pm,
                    "Tislelizumab",
                    arm,
                    f"Tm{j}",
                    "nanoDSF",
                    v,
                    "°C",
                    f"Table 1 row {i} col 9 peak {j}",
                    temp=arm.split()[0] if "°C" in arm else "",
                    hours=24 if arm.endswith(" 4") else "",
                )
    pm = "PMC4581217"
    agg, th = tables(pm)
    for i, (a, b) in enumerate(zip(agg[1:], th[1:], strict=True), 2):
        assert a[0] == b[0]
        for n, k, end, meth, unit in [
            (1, 1, "Tagg", "DLS", "°C"),
            (1, 3, "Z-average", "DLS", "nm"),
            (2, 1, "Tm", "DSC", "°C"),
            (2, 5, "Tm_alpha_loss", "Raman", "°C"),
            (2, 6, "Tm_beta_gain", "Raman", "°C"),
        ]:
            add(
                pm,
                "beta-lactoglobulin",
                "pH " + a[0],
                end,
                meth,
                (a if n == 1 else b)[k],
                unit,
                f"Table {n} row {i} col {k + 1}",
                ph=a[0],
                linkage="same_formulation",
                quality="buffer_changes_with_ph",
            )
    pm = "PMC4839713"
    for i, r in enumerate(tables(pm)[0][1:], 2):
        for j, end in enumerate(["t_half_denaturation", "non_aggregated_limit"], 1):
            add(
                pm,
                "BSA",
                f"{r[0]} °C",
                end,
                "kinetic parameter",
                r[j],
                "min" if j == 1 else "fraction",
                f"Table 1 row {i} col {j + 1}",
                ph=7,
                temp=r[0],
                denominator="not_ratio" if j == 1 else "unfolded protein",
            )
    pm = "PMC5986994"
    for i, r in enumerate(tables(pm)[0][2:], 3):
        for k, end, method, unit in [
            (1, "carbonyl", "carbonyl assay", "nmol/mg HSA"),
            (2, "alpha_helix", "CD", "%"),
            (4, "Tm", "DSC", "°C"),
        ]:
            add(
                pm,
                "HSA",
                r[0],
                end,
                method,
                r[k],
                unit,
                f"Table 1 row {i} col {k + 1}",
                channel="chemical" if k == 1 else "physical",
                denominator={1: "HSA mass", 2: "secondary structure content", 4: "not_ratio"}[k],
                ph=7.4,
                hours=r[0].split()[0],
            )
    pm = "PMC6601562"
    t = doc_tables(pm)[0]
    for i, r in enumerate(t[1:], 2):
        for j, v in enumerate(r[1:], 1):
            add(
                pm,
                r[0],
                t[0][j],
                "collision_cross_section",
                "TWIMS",
                v,
                "Å²",
                f"DOCX SI Table 1 row {i} col {j + 1}",
                temp=25 if j >= 3 else "",
                quality="age_in_label",
            )
    pm = "PMC6975629"
    for i, r in enumerate(tables(pm)[0][2:], 3):
        for k, end, method in [
            (3, "KD", "ITC"),
            (6, "KD", "SPR"),
            (7, "Tm1", "DSF"),
            (8, "Tm2", "DSF"),
        ]:
            add(
                pm,
                r[0],
                "VHH/mCherry study",
                end,
                method,
                r[k],
                "nM" if k < 7 else "°C",
                f"Table 1 row {i} col {k + 1}",
                channel="function" if k < 7 else "physical",
                linkage="same_construct",
            )
    pm = "PMC7990158"
    for i, r in enumerate(tables(pm)[0][1:], 2):
        for k in (1, 2):
            add(
                pm,
                r[0],
                "Fc thermal scan",
                f"Tm{k}",
                "thermal scan",
                r[k],
                "°C",
                f"Table 1 row {i} col {k + 1}",
                linkage="same_construct",
            )
    pm = "PMC8409793"
    for i, r in enumerate(doc_tables(pm)[0][1:-1], 2):
        add(
            pm,
            r[0],
            "antibody panel",
            "Tm",
            "thermal scan",
            r[3],
            "°C",
            f"DOCX Table S1 row {i} col 4",
            linkage="same_material_only",
        )
        add(
            pm,
            r[0],
            "antibody panel",
            "storage_aggregation",
            "ordinal",
            r[4],
            "ordinal",
            f"DOCX Table S1 row {i} col 5",
            temp=4,
            linkage="same_material_only",
        )
    keys = [(x["pmcid"], x["material"], x["arm"], x["method"], x["endpoint"]) for x in data]
    assert len(keys) == len(set(keys))
    assert {r["pmcid"] for r in rows(HERE / "review.csv")} == set(PAPERS)
    assert {r["pmcid"] for r in rows(HERE / "review.csv") if r["decision"] == "extracted"} == {
        r["pmcid"] for r in data
    } | {"PMC12407640", "PMC12505263"}
    assert len(data) == 737 and sum(x["value"] != "" for x in data) == 605
    assert len(rows(HERE / "review.csv")) == 42
    for paper in PAPERS:
        source(paper, ".xml")
    emit("readouts.csv", data)


if __name__ == "__main__":
    ph_panels()
    light()
    readouts()
