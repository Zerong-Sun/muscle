"""Published industrial enzyme assays. Counts are study cells, not independent experiments."""

import argparse
import hashlib
import re

from extract import HOME, LIT, PAPERS, float_prefix, read, save, table, txt, xml


def verify(pm, *snippets):
    body = txt(xml(pm).find("body"))
    for value in snippets:
        if value not in body:
            raise ValueError((pm, value))


def singles():
    out = []

    def add(material, temp, time, unit, tm, ph, tmph, status, where, note):
        out.append(
            dict(
                pmcid=pm,
                doi=PAPERS[pm]["doi"],
                material=material,
                temperature_c=temp,
                half_life_min="" if not time else float(time) * (60 if unit == "h" else 1),
                tm_c=tm,
                tm_method="DSC",
                half_ph=ph,
                tm_ph=tmph,
                half_raw=time,
                half_unit=unit,
                locator=where,
                status=status,
                note=note,
            )
        )

    pm = "PMC4632791"
    verify(pm, "about 90, 55, and 2 h", "half-life dropped to 12 min", "76.5 and 63.5 °C")
    (si,) = [
        r for r in read(LIT / "documents.csv") if r["pmcid"] == pm and r["kind"] == "supplement"
    ]
    file = HOME.parents[2] / si["local_file"]
    assert hashlib.sha256(file.read_bytes()).hexdigest() == si["sha256"]
    for temp, value in zip([60, 65, 70, 75], [90, 55, 2, 12], strict=True):
        add(
            "AcCel12B",
            temp,
            value,
            "h" if temp != 75 else "min",
            76.5,
            4.5,
            4.5,
            "approximate" if temp != 75 else "reported",
            "Results Fig. 4 and Fig. S1 p1",
            "半衰期和量热使用不同浓度乙酸盐。每行共享同一量热值。",
        )
    add(
        "AcCel12B",
        "",
        "",
        "",
        63.5,
        "",
        7,
        "tm_only",
        "Results Fig. S1 p1",
        "磷酸盐缓冲，另一个pH，不能与酸性条件下半衰期合并。",
    )
    pm = "PMC9617004"
    verify(
        pm,
        "half-lives at 85, 90 and 95 oC were 60, 25, and 10 h",
        "it was 96 oC",
        "50 mM PBS buffer (pH 6.0)",
    )
    for temp, value in zip([85, 90, 95], [60, 25, 10], strict=True):
        add(
            "BcelFp",
            temp,
            value,
            "h",
            96,
            6,
            6,
            "reported",
            "Results Fig. 4D-E",
            "单材料失活曲线。每行共享同一量热值。",
        )
    return out


def activity():
    out = []

    def add(
        name,
        temp,
        raw,
        loc,
        note,
        ph="",
        duration="",
        metric="half_life",
        unit="min",
        relation="=",
        substrate="",
        denominator="time to half activity",
        status="reported",
    ):
        out.append(
            dict(
                pmcid=pm,
                doi=PAPERS[pm]["doi"],
                material=name,
                temperature_c=temp,
                exposure_ph=ph,
                exposure_min=duration,
                substrate=substrate,
                endpoint=metric,
                unit=unit,
                denominator=denominator,
                relation=relation,
                raw=raw,
                value=float_prefix(raw),
                locator=loc,
                status=status,
                note=note,
            )
        )

    pm = "PMC10956057"
    verify(
        pm,
        "rAmyT5-E at 80 °C was 18 min, and that of rAmyT5-P was 9 min",
        "at the pH 6.0 for 60 min",
    )
    for name, raw in [("rAmyT5-E", "18"), ("rAmyT5-P", "9")]:
        add(
            name,
            80,
            raw,
            "Results Fig. 3B",
            "两种宿主制备物。糖基化状态不是可比位点修饰分数。",
            ph=6,
        )
    pm = "PMC5180356"
    t = table(pm, 2)
    assert t[0][1] == "Relative activity (%)"
    for i, (name, a, tm) in enumerate(t[1:], 2):
        add(
            name,
            "",
            a,
            f"Table 2 r{i} c2",
            "以表中 WT=100 为参照。非热处理后读数。",
            metric="relative_activity",
            unit="%",
            denominator="WT activity",
            status="baseline",
        )
        add(
            name,
            "",
            tm,
            f"Table 2 r{i} c3",
            "同材料量热读数。",
            metric="tm_dsc",
            unit="degC",
            ph=7.4,
            denominator="transition midpoint",
            status="baseline",
        )
    pm = "PMC5376179"
    t = table(pm, 2)
    assert "65°C" in t[0][3]
    for i, row in enumerate(t[1:], 2):
        add(row[0], 65, row[3], f"Table 2 r{i} c4", "同表比活并非热处理后残活。", unit="h")
        add(
            row[0],
            "",
            row[4],
            f"Table 2 r{i} c5",
            "同材料比活。",
            metric="specific_activity",
            unit="U/mg",
            denominator="mg protein",
            status="baseline",
        )
    pm = "PMC5968413"
    verify(
        pm,
        "at 65°C the enzyme retained 0%, 50% and 90% activity after 24 hours at pH 4.0, 5.0 or 6.0",
        "less than 2 hours when pre-incubated at pH 6.0",
    )
    for ph, raw in [(4, "0"), (5, "50"), (6, "90")]:
        add(
            "mgCel6A",
            65,
            raw,
            "Results Fig. 5C",
            "未调回复测pH，失活与检测环境的贡献不可分。",
            ph=ph,
            duration=1440,
            metric="residual_activity",
            unit="%",
            substrate="CMC",
            denominator="non-incubated enzyme at same pH",
        )
    add(
        "mgCel6A",
        70,
        "2",
        "Results Fig. 5D",
        "原文只给小于2小时。",
        ph=6,
        unit="h",
        relation="<",
        status="bound",
    )
    pm = "PMC7045587"
    t = table(pm, 2)
    assert t[0][2] == "Activity (IU/mg)"
    seen = set()
    for i, row in enumerate(t[1:], 2):
        if len(row) == 4:
            s = row[0]
        name, raw, _ = row[-3:]
        seen.add((s, name))
        add(
            name,
            "",
            raw,
            f"Table 2 r{i}",
            "表中为比活均值及标准差，非热处理后活性。",
            metric="specific_activity",
            unit="IU/mg",
            denominator="mg protein",
            status="baseline",
            substrate=s,
        )
    t = table(pm, 3)
    assert t[1] == ["80 °C", "90 °C"]
    for i, row in enumerate(t[2:], 3):
        if len(row) == 4:
            s = row[0]
        name, *values = row[-3:]
        assert (s, name) in seen
        for temp, raw in zip([80, 90], values, strict=True):
            m = re.fullmatch(r"(\d+) min \(([\d.]+)%\)", raw)
            assert m
            stem = f"Table 3 r{i}, {temp} C"
            add(
                name,
                temp,
                m[1],
                stem,
                "在接近50%残活的取样时间报告，不视作精确拟合。",
                substrate=s,
                status="approximate",
            )
            add(
                name,
                temp,
                m[2],
                stem,
                "时长由接近半失活决定，不能用于前瞻时长模型。",
                metric="residual_activity",
                unit="%",
                duration=m[1],
                denominator="untreated enzyme",
                substrate=s,
                status="outcome_selected_time",
            )
    pm = "PMC7056624"
    t = table(pm, 1)
    assert t[1][:2] == ["60", "70"]
    for idx in [3, 6]:
        for col, temp in [(3, 60), (4, 70)]:
            add(
                t[idx - 1][0],
                temp,
                t[idx][col],
                f"Table 1 r{idx + 1} c{col + 1}",
                "由失活速率推算。图7正文自由酶60°C半小时残活已不足50%，与表中半衰期不符，整表暂隔离。",
                status="hold_conflict",
            )
    pm = "PMC11039872"
    verify(pm, "60°C were 13.1 min, 15 min, 15 min, and 27.7 min")
    for name, raw in zip(
        ["Mtxylan2", "28N", "28C", "28NC"], ["13.1", "15", "15", "27.7"], strict=True
    ):
        add(
            name,
            60,
            raw,
            "Results Fig. 9",
            "图注同时列出pH 6和6.5，逐材料指派待核。",
            status="ph_unresolved",
        )
    pm = "PMC3561394"
    verify(pm, "T1/2 of 2.0 h at 80°C and 15 min at 90°C")
    for temp, raw, unit in [(80, "2.0", "h"), (90, "15", "min")]:
        add("rMxyl", temp, raw, "Results Fig. 3C", "不把最适pH当作处理pH。", unit=unit)
    pm = "PMC7193231"
    verify(pm, "Following incubation at 70°C, the enzyme exhibited a half-life of more than 4 h")
    add(
        "XynDZ5",
        70,
        "4",
        "Results Fig. 4",
        "原文只报告大于4小时。",
        unit="h",
        relation=">",
        status="bound",
    )
    pm = "PMC7866670"
    t = table(pm, 1)
    verify(pm, "at 50 °C was about 28 min", "0, 5, 10, 15, 20 and 25 min")
    for i, row in enumerate(t[1:], 2):
        for j in [1, 2]:
            add(
                t[0][j],
                int(row[0]),
                row[j],
                f"Table 1 r{i} c{j + 1}",
                "单位依据结果段。观测至25 min，较长半衰期属于外推。",
                status="extrapolated" if float_prefix(row[j]) > 25 else "reported",
            )
    return out


def kinetics():
    pm = "PMC7151638"
    out = []
    for n in [3, 4]:
        t = table(pm, n)
        assert t[0][1:] == ["pH 7", "pH 5.5"]
        assert t[1][0:2] == ["Km (g/L)", "kcat (1/s)"]
        for r, row in enumerate(t[2:], 3):
            substrate, temperature = row[0].split(", ")
            for j, ph in [(1, 7), (3, 5.5)]:
                km, kcat = row[j : j + 2]
                state = {"ND": "below_assay", "N/A": "not_assayed"}.get(km, "reported")
                if state != "reported":
                    assert km == kcat
                out.append(
                    dict(
                        pmcid=pm,
                        doi=PAPERS[pm]["doi"],
                        material="CkXyn10C" if n == 3 else "CBM22-CBM22-CkXyn10C",
                        substrate=substrate,
                        temperature_c=int(temperature[:2]),
                        reaction_ph=ph,
                        assay_min=5,
                        enzyme_nm=50 if n == 3 or "50 nM" in temperature else 500,
                        km_g_l=float_prefix(km) if state == "reported" else "",
                        kcat_per_s=float_prefix(kcat) if state == "reported" else "",
                        km_raw=km,
                        kcat_raw=kcat,
                        locator=f"Table {n} r{r} pH {ph}",
                        status=state,
                        note="均值及标准误。酶浓度依表头和单行例外。反应动力学不作为失活标签。",
                    )
                )
    return out


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--write", action="store_true")
    opt = p.parse_args()
    for name, func in [("thermal_text", singles), ("activity", activity), ("kinetics", kinetics)]:
        save(HOME / (name + ".csv"), func(), opt.write)
