"""Review of published measurements, keyed by study, material, condition and source cell."""

import csv
import hashlib
import re
from functools import cache
from pathlib import Path
from xml.etree import ElementTree as ET

ROOT = Path(__file__).resolve().parent
V6 = ROOT.parent / "v6_literature"
PAPERS = {
    r["pmcid"]: r
    for r in csv.DictReader((V6 / "papers.csv").open())
    if r["topic"] in ("pressure", "md") and r["review_status"] == "indexed"
}
FILES = {
    r["pmcid"]: r
    for r in csv.DictReader((V6 / "documents.csv").open())
    if r["kind"] == "article" and r["pmcid"] in PAPERS
}


def txt(node):
    return " ".join("".join(node.itertext()).split())


@cache
def article(pm):
    asset = FILES["PMC" + pm]
    data = Path(asset["local_file"]).read_bytes()
    if hashlib.sha256(data).hexdigest() != asset["sha256"]:
        raise ValueError(pm)
    return ET.fromstring(data)


def table(pm, num):
    wrap = article(pm).findall(".//table-wrap")[num - 1]
    return [[txt(c) for c in tr] for tr in wrap.findall(".//tr")]


def save(name, rows):
    with (ROOT / (name + ".csv")).open("w", newline="") as fp:
        w = csv.DictWriter(fp, fieldnames=list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def number(x):
    m = re.match(r"[<>]?\s*([-+.0-9]+)", x.strip().replace("−", "-"))
    return float(m[1]) if m else None


def thermal():
    rows = []

    def add(
        p, mat, ref, temp, half, tm, method, loc, status="paired", note="", hp="", tp="", unit="min"
    ):
        val = number(half)
        if val is None:
            status = "unmeasured"
        elif half.startswith(">"):
            status = "bound"
        rows.append(
            dict(
                pmcid="PMC" + p,
                doi=PAPERS["PMC" + p]["doi"],
                material=mat,
                panel=f"PMC{p}|{temp}",
                reference=int(ref),
                temperature_c=temp,
                half_life_min=(val / 60 if unit == "s" else val) if val else "",
                tm_c=number(tm),
                tm_method=method,
                half_ph=hp,
                tm_ph=tp,
                half_raw=half,
                tm_raw=tm,
                half_unit=unit,
                locator=loc,
                status=status,
                note=note,
            )
        )

    p = "10883975"
    assert "90 °C" in txt(article(p)) and "95 °C" in txt(article(p))
    for n, r in enumerate(table(p, 1)[1:], 2):
        add(
            p,
            r[0],
            r[0] == "WT",
            "",
            r[4],
            r[5],
            "DSC",
            f"Table 1 r{n} c5–6",
            "temperature_conflict",
            "方法段为90 °C，表1及结果为95 °C。按秒转分钟，暂不入模。",
            unit="s",
        )
    p = "13763107"
    for n, r in enumerate(table(p, 1)[1:], 2):
        add(
            p,
            r[0],
            r[0] == "Wild-type",
            45,
            r[3],
            r[1],
            "DSF",
            f"Table 1 r{n} c4,c2",
            hp=6,
            note="仅部分构建体给出半衰期。",
        )
    p = "9105970"
    for n, r in enumerate(table(p, 3)[1:], 2):
        add(p, r[0], r[0] == "Wild-type", 60, r[1], r[2], "DSC", f"Table 3 r{n} c2–3")
    p = "9778158"
    for n, r in enumerate(table(p, 3)[1:], 2):
        add(
            p,
            r[0],
            r[0] == "WT",
            55,
            r[3],
            r[1],
            "DSF",
            f"Table 3 r{n} c4,c2",
            note="同温度，参考与另一材料的取样时间窗不同。",
        )
    p = "6383135"
    t = table(p, 5)
    for idx, temp in [(4, 25), (7, 37)]:
        assert "without" in t[idx][0] and "Without" in t[14][0]
        for j, mat in enumerate(t[0][1:], 1):
            add(
                p,
                mat,
                j == 1,
                temp,
                t[idx][j],
                t[14][j],
                "CD",
                f"Table 5 r{idx + 1},r15 c{j + 1}",
                tp=8,
                note="仅配对无甲苯条件。有甲苯时两终点浓度不同。",
            )
    return rows


def readings():
    rows = []

    def add(pm, mat, arm, metric, unit, raw, loc, note, channel="experimental", quality="reported"):
        relation = raw.strip()[0] if raw.strip()[:1] in ["<", ">"] else "="
        if raw in ["/", "", "—", "-"]:
            quality = "not_reported"
        if quality != "not_reported" and number(raw) is None:
            raise ValueError((pm, raw))
        rows.append(
            dict(
                pmcid="PMC" + pm,
                material=mat,
                arm=arm,
                channel=channel,
                endpoint=metric,
                unit=unit,
                raw=raw,
                value=number(raw),
                relation=relation if quality != "not_reported" else "",
                locator=loc,
                denominator_or_note=note,
                quality=quality,
            )
        )

    p = "11353826"
    for i, t in enumerate([table(p, 1), table(p, 2)], 1):
        labels = t[1]
        seen = set()
        for n, r in enumerate(t[2:], 3):
            prefix = r[: -len(labels)]
            for a in prefix:
                if "%" in a:
                    cg = a
                else:
                    pressure = float(a.split()[0])
            arm = f"{cg} κ-CG, {pressure:g} MPa"
            assert arm not in seen
            seen.add(arm)
            for lab, raw in zip(labels, r[-len(labels) :], strict=True):
                unit = "ms" if lab.startswith("T") else "%"
                add(
                    p,
                    "WPI/κ-CG",
                    arm,
                    lab,
                    unit,
                    raw,
                    f"Table {i} r{n} {lab}",
                    (
                        "LF-NMR relaxation or peak fraction"
                        if i == 1
                        else "SDS-PAGE component fraction"
                    )
                    + "; 30 min per table footnote, n=3",
                )
        assert len(seen) == 12
    p = "8916044"
    t = table(p, 4)
    for n, r in enumerate(t[1:], 2):
        if r[0]:
            mat = r[0]
        if r[1]:
            pressure = r[1]
        for j, raw in enumerate(r[3:], 3):
            add(
                p,
                mat,
                f"{pressure} MPa, {r[2]} min",
                t[0][j].split(" (")[0],
                "%",
                raw,
                f"Table 4 r{n} c{j + 1}",
                "FTIR fractions. Preserve source alpha-coil label.",
            )
    t = table(p, 3)
    for n, r in enumerate(t[2:], 3):
        if r[0]:
            cond = r[0]
        if r[1]:
            wpi = r[1]
        if r[2]:
            cg = r[2]
        for j in [3, 4, 5]:
            add(
                p,
                f"WPI {wpi}%, κ-CG {cg}%",
                cond,
                t[1][j],
                "source scale" if j == 3 else "1",
                r[j],
                f"Table 3 r{n} c{j + 1}",
                "Power-law fit; — denotes untreated. Table 1 ends at 0.75%, Table 3 reports 0.7%.",
                quality="formulation_conflict" if cg == "0.7" else "reported",
            )
    p = "5302329"
    for n, r in enumerate(table(p, 2)[2:], 3):
        for j, arm in enumerate(["native", "550 MPa, 20 °C"], 1):
            add(
                p,
                "WPI hydrolysate",
                arm,
                "CZE_peak_" + r[0],
                "%",
                r[j],
                f"Table 2 r{n} c{j + 1}",
                "Area relative to entire electropherogram, not a peptide identity.",
            )
    p = "8899502"
    for n, r in enumerate(table(p, 1)[1:], 2):
        for j, (metric, unit) in enumerate(
            [("modification", "%"), ("optimal_activity", "U/g"), ("relative_activity", "%")], 1
        ):
            add(
                p,
                r[0],
                "assay at respective optimum",
                metric,
                unit,
                r[j],
                f"Table 1 r{n} c{j + 1}",
                "Native CALB 100% for relative activity. "
                "Missing native modification not set to zero.",
            )
    t = table(p, 4)
    for n, r in enumerate(t[1:], 2):
        for j in [1, 2, 3]:
            add(
                p,
                t[0][j].removeprefix("Rg (").removesuffix(")/nm"),
                r[0] + " K",
                "Rg",
                "nm",
                r[j],
                f"Table 4 r{n} c{j + 1}",
                "Different temperature protocol from Table 1.",
                "simulation",
            )
    p = "13763107"
    for n, r in enumerate(table(p, 2)[1:], 2):
        add(
            p,
            r[0],
            "free thiol assay",
            "free_thiol",
            "mol/mol",
            r[1],
            f"Table 2 r{n} c2",
            "Per molecule. Material-level only. Mut2D is the last entry of Table 1.",
        )
    p = "10706272"
    t = table(p, 1)
    for j, mat in enumerate(t[0][1:], 1):
        add(
            p,
            mat,
            "80 °C, pH 9, 90 min",
            "residual_activity",
            "%",
            t[1][j],
            f"Table 1 r2 c{j + 1}",
            "Single endpoint. Not an inactivation half-life.",
        )
        add(
            p,
            mat,
            "DSC",
            "Tm",
            "°C",
            t[2][j],
            f"Table 1 r3 c{j + 1}",
            "Thermal scan; same material as activity.",
        )
    p = "8745443"
    for n, r in enumerate(table(p, 1)[1:], 2):
        for temp, v in zip([60, 65, 70], r[5].split("/"), strict=True):
            add(
                p,
                r[0],
                f"{temp} °C",
                "half_life",
                "min",
                v,
                f"Table 1 r{n} c6 {temp} °C",
                "Thermal inactivation time, not optimum temperature.",
            )
    p = "6334952"
    t = table(p, 2)
    for j in [1, 2, 3]:
        add(
            p,
            t[0][j],
            "60 °C",
            "half_life",
            "min",
            t[3][j],
            f"Table 2 r4 c{j + 1}",
            "pH range in Table 2 uses a separate retention threshold.",
        )
    p = "11727178"
    for n, r in enumerate(table(p, 2)[1:], 2):
        add(
            p,
            r[0],
            "50 °C",
            "half_life",
            "min",
            r[1],
            f"Table 2 r{n} c2",
            "Observed inactivation time. Table 1 computational scores excluded.",
        )
    p = "4133394"
    for n, r in enumerate(table(p, 3)[1:], 2):
        for j, m in [(1, "WT"), (2, "6B")]:
            add(
                p,
                m,
                r[0].split()[0] + " K",
                "mean_RMSD",
                "nm",
                r[j],
                f"Table 3 r{n} c{j + 1}",
                "Simulation only. No experimental label.",
                "simulation",
            )
    p = "10670289"
    for n, r in enumerate(table(p, 2)[1:], 2):
        if len(r) == 6:
            temperature = r[0]
        for j, metric, unit in [(-3, "Km", "mM"), (-2, "kcat", "s^-1")]:
            add(
                p,
                "Lip-IM",
                temperature + ", " + r[-5],
                metric,
                unit,
                r[j],
                f"Table 2 r{n} {metric}",
                "Substrate-specific kinetics, not retained activity. "
                "Ratio column omitted due to unit ambiguity.",
            )
    p = "4388643"
    for n, r in enumerate(table(p, 3)[1:], 2):
        add(
            p,
            r[0],
            r[1] + ", °C/pH " + r[-1],
            "specific_activity",
            "U/mg",
            r[2],
            f"Table 3 r{n} c3",
            "Each substrate at its stated optimum. Glycosylation status is categorical.",
        )
    p = "7563424"
    for n, r in enumerate(table(p, 2)[1:], 2):
        if len(r) == 5:
            salt = r[0]
        for j, metric, unit in [(-3, "Km", "mg/mL"), (-2, "kcat", "s^-1")]:
            add(
                p,
                "Xyl88",
                salt + " M NaCl, " + r[-4],
                metric,
                unit,
                r[j],
                f"Table 2 r{n} {metric}",
                "Substrate-specific kinetics, not retained activity.",
            )
    p = "7532254"
    row = article(p).findall(".//table-wrap")[1].findall(".//tr")[1]
    assert txt(row[5]) == "This study"
    for j, (temp, half, rate) in enumerate(
        zip(*(c.findall("p") for c in row[2:5]), strict=True), 1
    ):
        for label, c, unit in [("half_life", half, "h"), ("K", rate, "h^-1")]:
            add(
                p,
                "Lac2",
                txt(temp) + " °C",
                label,
                unit,
                txt(c),
                f"Table 2 r2 {label} item {j}",
                "ABTS, original results only. Other studies in the same table excluded.",
            )
    p = "12559484"
    for n, r in enumerate(table(p, 2)[1:], 2):
        add(
            p,
            "V171S",
            r[0] + ", 65 °C, 30 min",
            "relative_activity",
            "%",
            r[2],
            f"Table 2 r{n} c3",
            "Table control=100%; solvents 25% v/v; dispersion absent from numeric cells.",
        )
    return rows


if __name__ == "__main__":
    heat = thermal()
    raw = readings()
    assert len(set((i["pmcid"], i["locator"]) for i in raw)) == len(raw)
    assert len(set((i["panel"], i["material"]) for i in heat)) == len(heat)
    assert all(i["pmcid"] in PAPERS for i in heat + raw)
    print(len(heat), len(raw), len(set(i["pmcid"] for i in heat + raw)))
    save("thermal", heat)
    save("readouts", raw)
